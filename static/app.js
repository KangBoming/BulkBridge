"use strict";

const byId = (id) => document.getElementById(id);
const count = (value) => value.toLocaleString("en-US");
const selected = new Map();
let config;
let reference;
let upload;
let example = false;
let previousUnit;
let currentJob;
let activeOption = -1;
let pollTimer;
let viewId = 0;
let availabilityCheck = 0;
let validationCheck = 0;
const pageSize = 20;
// A hosted page must never fall back to plaintext uploads if its transport fails to load.
const hosted = Boolean(byId("demo") || document.querySelector('script[src*="/transport.js"]'));
const jobId = hosted ? /^[0-9a-f]{64}$/ : /^[A-Za-z0-9_-]{32}$/;

// Use differences between live responses. A reopened job may already be nearly
// complete, and time spent in the queue or encoding RNA cannot predict throughput.
const remainingTime = (() => {
  const limit = 90000;
  let points = [], total, lastAdvance, staleTimer;
  function show(value, note) {
    byId("eta-value").textContent = value;
    byId("eta-note").textContent = note;
    byId("eta").hidden = false;
  }
  function reset() {
    window.clearTimeout(staleTimer);
    points = [];
    lastAdvance = total = undefined;
    byId("eta").hidden = true;
  }
  function stale() {
    reset();
    show("Waiting for an update", "The estimate will refresh when progress resumes.");
  }
  function format(seconds) {
    if (seconds < 60) return "Less than 1 min";
    const minutes = Math.max(1, Math.round(seconds / 60));
    const h = Math.floor(minutes / 60), m = minutes % 60;
    return "About " + [h && h + " h", m && m + " min"].filter(Boolean).join(" ");
  }
  function update(data, large) {
    const n = data.completed, now = performance.now();
    if (data.status === "queued") {
      reset();
      return show("In queue", "Timing starts when proteins are being predicted.");
    }
    if (data.status !== "running" || !Number.isInteger(n) || n < 0 ||
        !Number.isInteger(data.total) || data.total <= 0 || n > data.total) return reset();
    if (!n || n === data.total) {
      reset();
      return n ? show("Finishing up", "Preparing the results.") :
        show("Preparing inputs", "An estimate will appear after the first predictions.");
    }
    const prev = points.at(-1);
    if (prev && (n < prev.n || total !== data.total || now - prev.t >= limit)) reset();
    total = data.total;
    if (!points.length || n > points.at(-1).n) lastAdvance = now;
    if (now - lastAdvance >= limit) return stale();
    window.clearTimeout(staleTimer);
    staleTimer = window.setTimeout(stale, limit - (now - lastAdvance));
    points.push({t:now, n});
    const cutoff = now - (large ? 240000 : 30000);
    while (points.length > 2 && points[1].t <= cutoff) points.shift();
    const elapsed = (now - points[0].t) / 1000, gained = n - points[0].n;
    if (elapsed < (large ? 18 : 3) || gained < (large ? 3 : 1)) {
      return show("Estimating…", "Measuring the current prediction speed.");
    }
    const rate = gained / elapsed;
    const perMinute = (60 * rate).toLocaleString("en-US", {maximumFractionDigits:1});
    show(format((total - n) / rate), perMinute + " proteins/min based on recent progress");
  }
  document.addEventListener("visibilitychange", () => {
    if (!document.hidden && points.length && performance.now() - lastAdvance >= limit) stale();
  });
  return {reset, update};
})();

function announce(text = "") {
  byId("notice").textContent = text;
  byId("notice").hidden = !text;
  if (text) byId("notice").scrollIntoView({block: "nearest"});
}

function element(tag, text, className = "") {
  const node = document.createElement(tag);
  node.textContent = text;
  node.className = className;
  return node;
}

async function request(url, options = {}) {
  const response = hosted ? await routeRequest(url, options) :
    await fetch(url, {...options, mode: "same-origin", credentials: "same-origin", redirect: "error"});
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    const message = typeof body.detail === "string" ? body.detail : "Request failed (" + response.status + ").";
    const error = new Error(message);
    error.status = response.status;
    throw error;
  }
  return response;
}

function describeUnit() {
  const unit = byId("unit").value;
  let note = "Select the unit used in every sample.";
  if (unit === "counts") {
    note = "TPM is approximated from counts using fixed human exon union lengths for matched genes.";
  } else if (unit === "rpkm" || unit === "fpkm") {
    note = "Matched genes are normalized to one million per sample to obtain TPM.";
  }
  byId("unit-note").textContent = note;
}

function setFile(file, synthetic = false) {
  announce();
  if (file && (!/\.(csv|tsv)$/i.test(file.name) || file.size === 0)) {
    setFile();
    announce("Choose a nonempty CSV or TSV matrix.");
    return;
  }
  if (file && file.size > config.max_mb * 1024 * 1024) {
    setFile();
    announce("The file exceeds the " + config.max_mb + " MiB upload limit.");
    return;
  }
  if (example && !synthetic) byId("unit").value = previousUnit;
  if (!example && synthetic) previousUnit = byId("unit").value;
  const replacing = Boolean(upload);
  upload = file;
  example = synthetic;
  byId("file-input").value = "";
  byId("pick-file").hidden = Boolean(file);
  byId("chosen").hidden = !file;
  byId("filename").textContent = file?.name || "";
  byId("file-note").textContent = synthetic ? "Synthetic example · 2 samples" :
    file ? count(Math.ceil(file.size / 1024)) + " KB" : "";
  if (synthetic) byId("unit").value = "ln1p-tpm";
  byId("unit").disabled = synthetic;
  describeUnit();
  BBGuide.match(upload, byId("unit").value, example, replacing);
}

function closeOptions() {
  byId("options").hidden = true;
  byId("target").setAttribute("aria-expanded", "false");
  byId("target").removeAttribute("aria-activedescendant");
  activeOption = -1;
}

function drawSelected() {
  const chips = byId("selected");
  chips.replaceChildren();
  for (const [id, protein] of selected) {
    const label = protein.symbol || id;
    const button = element("button", label);
    button.type = "button";
    button.title = id;
    button.setAttribute("aria-label", "Remove " + label);
    button.append(byId("guide").querySelector("button svg").cloneNode(true));
    button.onclick = () => {
      selected.delete(id);
      drawSelected();
      byId("target").focus();
    };
    chips.append(button);
  }
  byId("target-count").textContent = selected.size + " / " + config.max_targets;
  byId("clear").hidden = !selected.size;
  byId("target").disabled = selected.size >= config.max_targets;
  byId("target").placeholder = byId("target").disabled ? "Target limit reached" : "Search by gene symbol or Ensembl ID";
  closeOptions();
}

async function describeValidation() {
  const attempt = ++validationCheck;
  const note = byId("explore-note");
  note.hidden = false;
  note.setAttribute("role", "status");
  const group = BBData.bundled(reference.id) ? "" : reference.name + " · ";
  note.textContent = group + "Checking validation status…";
  const info = await BBData.performance(reference.id);
  if (attempt !== validationCheck) return;
  note.dataset.validation = info.status;
  note.textContent = group + BBData.describe(info) + (info.status === "complete" ?
    " OOF correlations describe performance on held-out samples within this reference." :
    " Use predictions for exploratory research with a matching tissue or cell type.") +
    BBData.caution(reference);
}

window.addEventListener("bb-validation-refresh", () => {
  if (reference && !BBData.bundled(reference.id)) describeValidation();
});

function selectReference() {
  const initial = !reference;
  reference = config.references.find((item) => item.id === byId("reference").value);
  if (!reference || !BBGuide.allowed(reference.id)) {
    reference=undefined;
    validationCheck++;
    availabilityCheck++;
    config.online=false;
    byId("run").disabled=true;
    byId("reference").title="";
    byId("reference-note").textContent=byId("reference").disabled?"Select a matrix and complete both required fields.":"Review the source match and choose a cohort to continue.";
    byId("ref-description").textContent="";
    byId("explore-note").hidden=byId("ref-loss").hidden=true;
    byId("panel-options").hidden=true;
    byId("health").textContent="Awaiting reference selection";
    byId("health").classList.remove("online");
    byId("check").hidden=true;
    byId("demo").hidden=false;
    selected.clear();
    closeOptions();
    return;
  }
  byId("panel-options").hidden=false;
  byId("reference").title = reference.name;
  byId("reference-note").textContent = count(reference.samples) + " profiles · " +
    count(reference.targets.length) + " proteins · " + reference.rank + " RNA components";
  const keep = [...selected.values()];
  selected.clear();
  const loss = byId("ref-loss");
  loss.hidden = true;
  loss.textContent = "";
  describeValidation();
  if (hosted) byId("demo").hidden = !BBData.bundled(reference.id);
  if (keep.length) {
    const keepIds = new Set(keep.map(p => p.id));
    for (const p of reference.targets) if (keepIds.has(p.id)) selected.set(p.id,p);
    const missing = keep.filter(p => !selected.has(p.id));
    if (missing.length && !byId("all").checked) {
      loss.textContent = "Unavailable in this panel and removed from selection — " +
        missing.map(p => p.symbol || p.id).join(", ");
      loss.hidden = false;
    }
  } else if (initial) {
    const targetCount = Math.min(config.max_targets, 4);
    for (const symbol of ["LGALS1", "CFL1", "VIM", "TPM1", "MTAP", "PRKAR1A"]) {
      if (selected.size === targetCount) break;
      const protein = reference.targets.find((item) => item.symbol === symbol);
      if (protein) selected.set(protein.id, protein);
    }
    for (const protein of reference.targets) {
      if (selected.size === targetCount) break;
      selected.set(protein.id, protein);
    }
  }
  byId("target").value = "";
  drawSelected();
  selectMode();
  window.BBGuide?.refresh();
}

function selectMode() {
  if (!reference) return;
  const full = byId("all").checked;
  closeOptions();
  byId("select-targets").hidden = full;
  byId("full-note").hidden = !full;
  const size = count(reference.targets.length);
  byId("panel-size").textContent = "(" + size + ")";
  byId("full-note").textContent = "Predicting all " + size + " proteins in " + reference.name +
    " can take several hours. Save the private link after submission to return and download the full TSV.";
}

function showOptions() {
  if (!reference) return;
  const field = byId("target");
  const list = byId("options");
  const query = field.value.trim().toUpperCase();
  const available = reference.targets.filter((protein) => !selected.has(protein.id));
  const matches = available.filter((protein) => (protein.symbol || "").toUpperCase().includes(query) ||
    protein.id.toUpperCase().includes(query));
  function score(protein) {
    const name = (protein.symbol || protein.id).toUpperCase();
    if (name === query || protein.id === query) return 0;
    return name.startsWith(query) || protein.id.startsWith(query) ? 1 : 2;
  }
  if (query) matches.sort((a,b) => score(a) - score(b));
  list.replaceChildren();
  matches.slice(0, 20).forEach((protein, i) => {
    const option = element("li", protein.symbol || protein.id);
    option.id = "option-" + i;
    option.setAttribute("role", "option");
    option.setAttribute("aria-selected", "false");
    if (protein.symbol) option.append(element("span", protein.id, "hint"));
    option.onmousedown = (event) => event.preventDefault();
    option.onclick = () => {
      selected.set(protein.id, protein);
      field.value = "";
      drawSelected();
    };
    list.append(option);
  });
  if (!matches.length) list.append(element("li", "No additional targets match this search.", "hint"));
  activeOption = -1;
  field.removeAttribute("aria-activedescendant");
  field.setAttribute("aria-expanded", "true");
  list.hidden = false;
}

function navigateOptions(event) {
  if (event.key === "Escape") {
    closeOptions();
    return;
  }
  if (!["Enter", "ArrowUp", "ArrowDown"].includes(event.key)) return;
  event.preventDefault();
  const list = byId("options");
  if (list.hidden) showOptions();
  const items = [...list.querySelectorAll('[role="option"]')];
  if (!items.length) return;
  if (event.key === "Enter") {
    items[Math.max(0, activeOption)].click();
    return;
  }
  if (activeOption >= 0) items[activeOption].setAttribute("aria-selected", "false");
  const step = event.key === "ArrowUp" ? -1 : 1;
  activeOption = activeOption < 0 ? (step < 0 ? items.length - 1 : 0) :
    (activeOption + step + items.length) % items.length;
  const next = items[activeOption];
  next.setAttribute("aria-selected", "true");
  byId("target").setAttribute("aria-activedescendant", next.id);
  next.scrollIntoView({block: "nearest"});
}

function displaySample(data) {
  const index = Math.max(0, byId("sample").selectedIndex);
  const results = data.results.map((target) => ({...target, value: target.values[index]}));
  results.sort((a,b) => (b.value ?? -Infinity) - (a.value ?? -Infinity));
  const extent = Math.max(1, Math.ceil(Math.max(...results.map((item) => Math.abs(item.value || 0))) * 2) / 2);
  byId("matched").textContent = count(data.matched_genes[index]) + " matched RNA genes";
  byId("low").textContent = "−" + extent;
  byId("high").textContent = "+" + extent;
  let page = 0;
  let filtered = results;
  function renderPage() {
    const start = page * pageSize;
    const end = Math.min(start + pageSize, filtered.length);
    byId("showing").textContent = filtered.length ?
      count(start + 1) + "–" + count(end) + " of " + count(filtered.length) : "No matching proteins";
    byId("prev").disabled = page === 0;
    byId("next").disabled = end >= filtered.length;
    byId("prev").hidden = byId("next").hidden = filtered.length <= pageSize;
    const pageRows = filtered.slice(start, end);
    displayRows(pageRows, extent);
    BBRange.singlePage(pageRows,index);
  }
  function filterResults() {
    const query = byId("filter").value.trim().toUpperCase();
    filtered = query ? results.filter((p) => (p.symbol || "").toUpperCase().includes(query) ||
      p.id.toUpperCase().includes(query)) : results;
    page = 0;
    renderPage();
  }
  byId("filter").oninput = filterResults;
  byId("prev").onclick = () => { page--; renderPage(); };
  byId("next").onclick = () => { page++; renderPage(); };
  filterResults();
}

function displayRows(results, extent) {
  const rows = byId("scores");
  rows.replaceChildren();
  for (const protein of results) {
    const row = document.createElement("tr");
    const label = element("td", "");
    const target = element("button",protein.symbol || protein.id,"dist-target");
    target.type="button";
    target.dataset.protein=protein.id;
    target.onclick=()=>BBRange.pickSingle(protein.id);
    label.append(target);
    if (protein.symbol) label.append(element("small", protein.id));
    const plot = document.createElement("td");
    const graph = element("div", "", "graph");
    graph.setAttribute("aria-hidden", "true");
    const n = protein.value;
    const valid = Number.isFinite(n);
    if (valid) {
      const bar = element("span", "", n < 0 ? "negative" : "");
      bar.style.width = String(Math.abs(n) / extent * 50) + "%";
      graph.append(bar);
    }
    plot.append(graph);
    const value = valid ? (n > 0 ? "+" : "") + n.toFixed(3) : "NA";
    row.append(label, plot, element("td", value), element("td","—","dist-rank"), BBCompare.cell(protein));
    rows.append(row);
  }
}

function displayResults(data, demo = false) {
  remainingTime.reset();
  byId("remove").close();
  byId("resume-upload").hidden = true;
  byId("resume-upload").onclick = null;
  byId("status").hidden = true;
  byId("prediction").hidden = true;
  byId("results").hidden = false;
  byId("erase").hidden = demo;
  byId("again").textContent = demo ? "Back to prediction" : "New prediction";
  byId("result-title").textContent = demo ? "Example results" : "Predicted abundance";
  const sampleCount = data.samples.length;
  const origin = demo ? "Precomputed synthetic example · " : example ? "Synthetic example · " : "";
  const source = config.references.find((item) => item.id === data.reference);
  byId("summary").textContent = origin + (source?.name || data.reference || reference.name) + " · " +
    sampleCount + (sampleCount === 1 ? " sample · " : " samples · ") + count(data.results.length) +
    (data.results.length === 1 ? " protein" : " proteins") +
    (demo ? "" : " · Results expire 24 hours after completion");
  byId("result-controls").hidden = data.results.length <= pageSize;
  byId("filter").value = "";
  const samples = byId("sample");
  samples.replaceChildren(...data.samples.map((sample) => new Option(sample, sample)));
  samples.onchange = () => displaySample(data);
  BBCompare.mount(data);
  displaySample(data);
  if (hosted) prepareDownload(data);
  else byId("download-results").href = currentJob + "/predictions.tsv";
  byId("result-title").focus();
}

function restoreForm() {
  remainingTime.reset();
  BBCompare.clear();
  window.clearTimeout(pollTimer);
  viewId++;
  if (location.hash.startsWith("#job=")) history.replaceState(null, "", location.pathname + location.search);
  byId("confirm").close();
  byId("remove").close();
  byId("private").hidden = true;
  byId("copied").textContent = "";
  byId("manual-link").value = "";
  byId("manual-link").hidden = true;
  byId("resume-upload").hidden = true;
  byId("resume-upload").onclick = null;
  byId("status").hidden = true;
  byId("results").hidden = true;
  byId("prediction").hidden = false;
  byId("inputs").disabled = false;
  byId("sample").onchange = null;
  byId("filter").oninput = null;
  byId("filter").value = "";
  byId("prev").onclick = null;
  byId("next").onclick = null;
  byId("sample").replaceChildren();
  byId("scores").replaceChildren();
  if (hosted) releaseResults();
  byId("download-results").removeAttribute("href");
  if (currentJob?.startsWith("./api/jobs/")) setFile();
  currentJob = null;
}

function fail(message) {
  restoreForm();
  announce(message);
  if (reference && config.online == null) checkAvailability();
}

function showStage(title) {
  remainingTime.reset();
  byId("inputs").disabled = true;
  byId("prediction").hidden = true;
  byId("stage").textContent = title;
  byId("progress").removeAttribute("value");
  byId("progress-label").textContent = "";
  byId("message").textContent = "";
  byId("timing").textContent = "";
  byId("leave").hidden = !currentJob;
  byId("cancel-job").hidden = !currentJob;
  byId("retry").hidden = true;
  byId("status").hidden = false;
  byId("stage").focus();
}

function openJob(id) {
  if (!jobId.test(id)) return fail("Invalid private job link. Check that you copied the entire link.");
  currentJob = "./api/jobs/" + id;
  history.replaceState(null, "", "#job=" + id);
  byId("private").hidden = false;
  showStage("Retrieving your prediction");
  updateJob();
}

function loadPrivateLink() {
  const hash = location.hash;
  restoreForm();
  setFile();
  if (hash.startsWith("#job=")) openJob(hash.slice(5));
  else {
    checkAvailability();
    if (hash === "#references" && window.BBGuide) {
      history.replaceState(null, "", location.pathname + location.search);
      window.BBGuide.open();
    }
    if (hash === "#performance" || (hosted && hash === "#example")) {
      history.replaceState(null, "", location.pathname + location.search);
      if (hash === "#performance") BBPerformance.open(reference?.id);
      else showDemo();
    }
  }
}

async function copyPrivateLink() {
  const link = location.href;
  const view = viewId;
  try {
    await navigator.clipboard.writeText(link);
    if (view === viewId) byId("copied").textContent = "Private link copied.";
  } catch {
    if (view !== viewId) return;
    byId("copied").textContent = "Select and copy the private link below.";
    const field = byId("manual-link");
    field.value = link;
    field.hidden = false;
    field.select();
  }
}

async function updateJob(reconnect = false) {
  const view = viewId;
  byId("retry").hidden = true;
  try {
    const response = await request(currentJob, hosted ? {refresh: reconnect} : {});
    const data = await response.json();
    if (view !== viewId) return;
    if (data.status === "completed") {
      displayResults(data);
      return;
    }
    if (["failed", "cancelled", "canceled"].includes(data.status)) {
      fail(data.message || "Prediction failed. Check the input matrix and try again.");
      return;
    }
    byId("stage").textContent = data.status === "queued" ? "Waiting in queue" : "Predicting proteins";
    byId("message").textContent = data.message || "";
    const large = data.full_panel ?? (data.total > config.max_targets);
    remainingTime.update(data, large);
    const source = config.references.find((item) => item.id === data.reference);
    byId("timing").textContent = (source ? source.name + " · " : "") +
      (large ? "Timing varies with GPU load. " : "") +
      "Results are available for 24 hours after completion.";
    if (data.total > 0) {
      byId("progress").max = data.total;
      byId("progress").value = data.completed;
      byId("progress-label").textContent = count(data.completed) + " / " + count(data.total);
    }
    pollTimer = window.setTimeout(updateJob, large ? 20000 : 2500);
  } catch (error) {
    if (view !== viewId) return;
    if (error.status === 404 || error.status === 410) {
      fail(error.message);
      return;
    }
    remainingTime.reset();
    byId("message").textContent = error.name==="TimeoutError" || error.name==="AbortError" ?
      "This status check timed out. Your job may still be running. Reconnect using the same private link." : error.message;
    byId("retry").hidden = false;
  }
}

function predict(event) {
  event.preventDefault();
  if (!reference || !BBGuide.allowed(reference.id) || reference.id!==byId("reference").value)
    return announce("Complete the sample details and choose a compatible reference.");
  if (!config.online) return;
  if (!upload) return announce("Choose an RNA matrix or load the synthetic example.");
  if (!byId("all").checked && !selected.size) return announce("Select at least one target protein.");
  announce();
  if (example) submitPrediction();
  else {
    byId("chosen-reference").textContent = "Selected reference — " + reference.name + ". " +
      (window.BBGuide?.reminder(reference.id) || "Check that this cohort matches your sample source.");
    byId("rna-only").checked = false;
    byId("consent").disabled = true;
    byId("confirm").showModal();
  }
}

async function submitPrediction() {
  if (!upload || !reference || !BBGuide.allowed(reference.id) ||
      reference.id!==byId("reference").value || !config.online || byId("inputs").disabled) return;
  if (!example && !byId("rna-only").checked) return;
  byId("confirm").close();
  const view = ++viewId;
  const body = new FormData();
  body.set("platform", "bulk-rna-seq");
  body.set("reference", reference.id);
  body.set("unit", byId("unit").value);
  body.set("targets", byId("all").checked ? "all" : [...selected.keys()].join(","));
  body.set("file", upload);
  showStage("Preparing your matrix");
  byId("timing").textContent = "Keep this tab open until your private link is available.";
  let transfer, confirming=false, inFlight=false;
  const resume=byId("resume-upload");
  const onUpload=(done,total,final,retry)=>{
    if (view!==viewId) return;
    confirming=final;
    byId("progress").max=total;
    byId("progress").value=done;
    byId("progress-label").textContent=Math.floor(100*done/total)+"%";
    byId("stage").textContent=final?"Confirming submission":"Uploading encrypted matrix";
    byId("message").textContent=retry?"Reconnecting securely · retry "+retry+" of 3":
      final?"Verifying the complete file and requesting your private link.":done+" of "+total+" parts received";
  };
  async function send() {
    if (inFlight || view!==viewId) return;
    inFlight=true;
    resume.hidden=true;
    byId("leave").hidden=true;
    try {
      if (hosted && !transfer) transfer=await prepareUpload(body);
      const response=await request("./api/jobs",{method:"POST",headers:{"X-BulkBridge":"1"},body,transfer,onUpload});
      const job=await response.json();
      if (view!==viewId) return;
      resume.onclick=null;
      upload=null;
      openJob(job.id);
    } catch (error) {
      if (view!==viewId) return;
      if (error.paused) {
        byId("stage").textContent=confirming?"Waiting for confirmation":"Upload paused";
        byId("message").textContent=error.message;
        resume.textContent=confirming?"Reconnect to submission":"Resume upload";
        resume.onclick=send;
        resume.hidden=false;
        byId("leave").hidden=false;
        return;
      }
      if (error.status===503 || (hosted && !error.status)) setAvailability(false);
      fail(error.name==="TimeoutError"?"The network timed out. Check your connection and retry.":error.message);
    } finally { inFlight=false; }
  }
  await send();
}

function setAvailability(online) {
  config.online = Boolean(online);
  const offline = !BBData.bundled(reference.id) ? "GPU unavailable for this reference." :
    "GPU unavailable. You can still view example results.";
  byId("health").textContent = hosted ? (online ? "GPU online" : offline) :
    (online ? "Local session connected" : "Local session unavailable");
  byId("health").classList.toggle("online", Boolean(online));
  byId("check").hidden = Boolean(online);
  byId("run").disabled = !online || !upload || !BBGuide.allowed(reference.id);
}

async function checkAvailability(refresh = false) {
  const attempt = ++availabilityCheck;
  if (!reference) return;
  config.online = false;
  byId("run").disabled = true;
  byId("check").hidden = true;
  byId("check").disabled = true;
  byId("health").classList.remove("online");
  byId("health").textContent = hosted ? "Checking GPU availability…" : "Connecting to local session…";
  try {
    let online = true;
    if (hosted) online = await checkGPU(reference.id, refresh);
    else if (refresh) await request("./api/config");
    if (attempt === availabilityCheck) setAvailability(online);
  } catch {
    if (attempt === availabilityCheck) setAvailability(false);
  } finally {
    if (attempt === availabilityCheck) byId("check").disabled = false;
  }
}

async function showDemo() {
  const demoRef=reference?.id||"procan";
  if (!hosted || !BBData.bundled(demoRef)) return;
  const view = ++viewId;
  announce();
  byId("inputs").disabled = true;
  byId("demo").textContent = "Loading example…";
  try {
    currentJob = "./api/demo/" + encodeURIComponent(demoRef);
    const data = await (await request(currentJob)).json();
    if (view === viewId) displayResults(data, true);
  } catch (error) {
    if (view === viewId) fail(error.message);
  } finally {
    byId("inputs").disabled = false;
    byId("demo").textContent = "View example results";
  }
}

async function loadExample() {
  byId("inputs").disabled = true;
  try {
    const response = await request(hosted ? "./example/example.tsv" : "./api/example.tsv");
    setFile(new File([await response.blob()], "bulkbridge-example.tsv"), true);
  } catch (error) {
    announce(error.message);
  } finally {
    byId("inputs").disabled = false;
  }
}

function confirmRemoval() {
  const running = !byId("status").hidden;
  byId("remove-title").textContent = running ? "Cancel this job?" : "Delete these results?";
  byId("remove-note").textContent = running ?
    "The prediction will stop and its private link will expire. This cannot be undone." :
    "This deletes the server copy and disables your private link. Download the TSV first if you need a copy.";
  byId("remove-confirm").textContent = running ? "Cancel job" : "Delete results";
  byId("remove").showModal();
}

async function removeJob() {
  remainingTime.reset();
  const view = ++viewId;
  window.clearTimeout(pollTimer);
  const running = !byId("status").hidden;
  const dialog = byId("remove");
  byId("remove-confirm").disabled = true;
  byId("keep").disabled = true;
  dialog.oncancel = (event) => event.preventDefault();
  try {
    await request(currentJob, {method: "DELETE", headers: {"X-BulkBridge": "1"}});
    if (view !== viewId) return;
    restoreForm();
    checkAvailability();
  } catch (error) {
    if (view !== viewId) return;
    if (error.status === 404 || error.status === 410) {
      fail(error.message);
      return;
    }
    dialog.close();
    announce(error.message);
    if (running) updateJob();
  } finally {
    dialog.oncancel = null;
    byId("remove-confirm").disabled = false;
    byId("keep").disabled = false;
  }
}

function drawBridge() {
  const context = byId("bridge").getContext("2d");
  context.scale(2, 2);
  const shades = ["#dce9ea", "#afd5d5", "#71b3b6", "#1d838e", "#e49168"];
  for (let row = 0; row < 9; row++) {
    const y = 13 + row * 10;
    const end = 13 + ((row * 5 + 1) % 9) * 10;
    context.beginPath();
    context.moveTo(108, y);
    context.bezierCurveTo(189, y, 199, end, 278, end);
    context.strokeStyle = row === 4 ? "#e49168" : "#a5c9cc";
    context.lineWidth = row === 4 ? 1.85 : 1.1;
    context.stroke();
    for (let col = 0; col < 10; col++) {
      const level = Math.floor(5 * Math.sin(57 * row + col * 75) ** 2) % 5;
      context.fillStyle = shades[level === 4 && row !== 4 ? 2 : level];
      context.fillRect(9 + col * 10, y - 3.5, 7, 7);
      const height = 1 + Math.floor(8 * Math.cos(row * 18 + 2) ** 2);
      if (col < height) {
        context.fillStyle = row === 4 ? shades[4] : shades[Math.min(3, 1 + Math.floor(col / 2))];
        context.beginPath();
        context.arc(283 + col * 10, end, 3.5, 0, 2 * Math.PI);
        context.fill();
      }
    }
  }
}

async function start() {
  drawBridge();
  byId("guide-open").onclick = () => byId("guide").showModal();
  byId("performance-open").disabled = true;
  try {
    config = await (await request("./api/config")).json();
    if (!config.references.length) throw new Error("No reference cohorts are available.");
    byId("reference").onchange = () => {
      selectReference();
      if (reference) checkAvailability();
    };
    byId("performance-open").disabled = false;
    byId("limits").textContent = "Ensembl gene IDs · CSV or TSV · " + config.max_mb + " MiB max";
    const privacy = "Keep the job link private. Results expire 24 hours after completion.";
    const policy = hosted ? "Public or de-identified research data only. Uploads are encrypted in your browser and processed on the research GPU. " :
      "Use de-identified profiles. Keep your local server running. ";
    byId("retention").textContent = policy + privacy;
    byId("privacy").textContent = privacy;
    byId("requirements").textContent = "Include at least " + count(config.min_genes) + " matched genes per sample. " +
      "The upload limit is " + config.max_samples + " samples and " + config.max_mb + " MiB per file.";
    byId("selected-range").textContent = "(1–" + config.max_targets + ")";
    describeUnit();
    BBGuide.init(config.references, () => [...selected.keys()]);
  } catch (error) {
    byId("health").textContent = hosted ? "GPU status unavailable" : "Local session unavailable";
    byId("retention").textContent = "Reference cohorts unavailable";
    announce(error.message + " Reload the page to reconnect.");
    return;
  }
  byId("example").onclick = loadExample;
  if (hosted) byId("demo").onclick = showDemo;
  byId("check").onclick = () => checkAvailability(true);
  byId("cancel").onclick = () => byId("confirm").close();
  byId("rna-only").onchange = () => { byId("consent").disabled = !byId("rna-only").checked; };
  byId("consent").onclick = submitPrediction;
  byId("unit").onchange = () => {
    describeUnit();
    BBGuide.match(upload, byId("unit").value, example);
  };
  byId("scope").onchange = selectMode;
  byId("file-input").onchange = (event) => setFile(event.target.files[0]);
  byId("pick-file").onclick = () => byId("file-input").click();
  byId("remove-file").onclick = () => setFile();
  const drop = byId("dropzone");
  drop.ondragover = (event) => {
    event.preventDefault();
    drop.classList.add("hover");
  };
  drop.ondragleave = () => drop.classList.remove("hover");
  drop.ondrop = (event) => {
    event.preventDefault();
    drop.classList.remove("hover");
    if (byId("inputs").disabled) return;
    if (event.dataTransfer.files.length !== 1) return announce("Drop one CSV or TSV matrix at a time.");
    setFile(event.dataTransfer.files[0]);
  };
  byId("target").oninput = showOptions;
  byId("target").onfocus = showOptions;
  byId("target").onclick = showOptions;
  byId("target").onblur = closeOptions;
  byId("target").onkeydown = navigateOptions;
  byId("clear").onclick = () => {
    selected.clear();
    drawSelected();
    byId("target").focus();
  };
  byId("prediction").onsubmit = predict;
  byId("retry").onclick = () => updateJob(true);
  byId("copy").onclick = copyPrivateLink;
  byId("leave").onclick = byId("again").onclick = () => {
    restoreForm();
    checkAvailability();
  };
  byId("cancel-job").onclick = byId("erase").onclick = confirmRemoval;
  byId("keep").onclick = () => byId("remove").close();
  byId("remove-confirm").onclick = removeJob;
  byId("inputs").disabled = false;
  window.addEventListener("hashchange", loadPrivateLink);
  if (location.hash) loadPrivateLink();
  else checkAvailability();
}

start();
