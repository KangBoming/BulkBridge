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
  const response = await routeRequest(url, options);
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    const message = typeof body.detail === "string" ? body.detail : "Request failed (" + response.status + ").";
    const error = new Error(message);
    error.status = response.status;
    throw error;
  }
  return response;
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
    announce("The file exceeds the " + config.max_mb + " MB upload limit.");
    return;
  }
  if (example && !synthetic) byId("unit").value = previousUnit;
  if (!example && synthetic) previousUnit = byId("unit").value;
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

function selectReference() {
  reference = config.references.find((item) => item.id === byId("reference").value);
  byId("reference-note").textContent = count(reference.samples) + " profiles · " +
    count(reference.targets.length) + " proteins · " + reference.rank + " RNA components";
  selected.clear();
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
  byId("target").value = "";
  drawSelected();
}

function showOptions() {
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
  const index = byId("sample").selectedIndex;
  const results = data.results.map((target) => ({...target, value: target.values[index]}));
  results.sort((a,b) => (b.value ?? -Infinity) - (a.value ?? -Infinity));
  const extent = Math.max(1, Math.ceil(Math.max(...results.map((item) => Math.abs(item.value || 0))) * 2) / 2);
  byId("matched").textContent = count(data.matched_genes[index]) + " matched RNA genes";
  byId("low").textContent = "−" + extent;
  byId("high").textContent = "+" + extent;
  const rows = byId("scores");
  rows.replaceChildren();
  for (const protein of results) {
    const row = document.createElement("tr");
    const label = element("td", protein.symbol || protein.id);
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
    row.append(label, plot, element("td", value));
    rows.append(row);
  }
}

function displayResults(data, demo = false) {
  byId("status").hidden = true;
  byId("prediction").hidden = true;
  byId("results").hidden = false;
  byId("erase").hidden = demo;
  byId("again").textContent = demo ? "Back to prediction" : "New prediction";
  byId("result-title").textContent = demo ? "Example results" : "Predicted abundance";
  const sampleCount = data.samples.length;
  const origin = demo ? "Precomputed synthetic example · " : example ? "Synthetic example · " : "";
  byId("summary").textContent = origin + reference.name + " · " +
    sampleCount + (sampleCount === 1 ? " sample · " : " samples · ") + data.results.length +
    (data.results.length === 1 ? " protein" : " proteins") +
    (demo ? "" : " · Server copy expires after " + config.retention_minutes + " min");
  const samples = byId("sample");
  samples.replaceChildren(...data.samples.map((sample) => new Option(sample, sample)));
  samples.onchange = () => displaySample(data);
  displaySample(data);
  prepareDownload(data);
  byId("result-title").focus();
}

function restoreForm() {
  byId("status").hidden = true;
  byId("results").hidden = true;
  byId("prediction").hidden = false;
  byId("inputs").disabled = false;
  byId("sample").onchange = null;
  byId("sample").replaceChildren();
  byId("scores").replaceChildren();
  releaseResults();
  byId("download-results").removeAttribute("href");
  currentJob = null;
}

function fail(message) {
  restoreForm();
  announce(message);
}

async function updateJob() {
  byId("retry").hidden = true;
  try {
    const response = await request(currentJob);
    const data = await response.json();
    if (data.status === "completed") {
      displayResults(data);
      return;
    }
    if (data.status === "failed") {
      fail(data.message || "Prediction failed. Check the input matrix and try again.");
      return;
    }
    byId("stage").textContent = data.status === "queued" ? "Waiting in queue" : "Predicting proteins";
    byId("message").textContent = data.message || "";
    if (data.total > 0) {
      byId("progress").max = data.total;
      byId("progress").value = data.completed;
      byId("progress-label").textContent = data.completed + " / " + data.total;
    }
    window.setTimeout(updateJob, 2200);
  } catch (error) {
    if (error.status === 404) {
      fail(error.message);
      return;
    }
    byId("message").textContent = error.message;
    byId("retry").hidden = false;
  }
}

function predict(event) {
  event.preventDefault();
  if (!config.online) return;
  if (!upload) return announce("Choose an RNA matrix or load the synthetic example.");
  if (!selected.size) return announce("Select at least one target protein.");
  announce();
  if (example) submitPrediction();
  else byId("confirm").showModal();
}

async function submitPrediction() {
  byId("confirm").close();
  const body = new FormData();
  body.set("reference", reference.id);
  body.set("unit", byId("unit").value);
  body.set("targets", [...selected.keys()].join(","));
  body.set("file", upload);
  byId("inputs").disabled = true;
  byId("prediction").hidden = true;
  byId("stage").textContent = "Submitting profiles";
  byId("progress").removeAttribute("value");
  byId("progress-label").textContent = "";
  byId("message").textContent = "";
  byId("status").hidden = false;
  byId("stage").focus();
  try {
    const response = await request("./api/jobs", {method: "POST", headers: {"X-BulkBridge": "1"}, body});
    const job = await response.json();
    currentJob = "./api/jobs/" + encodeURIComponent(job.id);
    updateJob();
  } catch (error) {
    if (error.status === 503) setAvailability(false);
    fail(error.message);
  }
}

function setAvailability(online) {
  config.online = Boolean(online);
  byId("health").textContent = online ? "GPU online" : "GPU unavailable. You can still view example results.";
  byId("health").classList.toggle("online", Boolean(online));
  byId("check").hidden = Boolean(online);
  byId("run").disabled = !online;
}

async function checkAvailability() {
  byId("check").disabled = true;
  byId("health").textContent = "Checking GPU availability…";
  try {
    const latest = await (await request("./api/config")).json();
    setAvailability(latest.online);
    announce();
  } catch (error) {
    setAvailability(false);
    announce("Could not check GPU availability. " + error.message);
  } finally {
    byId("check").disabled = false;
  }
}

async function showDemo() {
  announce();
  byId("inputs").disabled = true;
  byId("demo").textContent = "Loading example…";
  try {
    currentJob = "./api/demo/" + encodeURIComponent(reference.id);
    const data = await (await request(currentJob)).json();
    displayResults(data, true);
  } catch (error) {
    fail(error.message);
  } finally {
    byId("inputs").disabled = false;
    byId("demo").textContent = "View example results";
  }
}

async function loadExample() {
  byId("inputs").disabled = true;
  try {
    const response = await request("./example/example.tsv");
    setFile(new File([await response.blob()], "bulkbridge-example.tsv"), true);
  } catch (error) {
    announce(error.message);
  } finally {
    byId("inputs").disabled = false;
  }
}

async function removeResults() {
  byId("erase").disabled = true;
  byId("again").disabled = true;
  try {
    await request(currentJob, {method: "DELETE", headers: {"X-BulkBridge": "1"}});
    restoreForm();
    setFile();
  } catch (error) {
    announce(error.message);
  } finally {
    byId("erase").disabled = false;
    byId("again").disabled = false;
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
  try {
    config = await (await request("./api/config")).json();
    if (!config.references.length) throw new Error("No reference cohorts are available.");
    byId("reference").replaceChildren(...config.references.map((r) => {
      const source = r.id === "fudan-icca" ? "tumors" : "cell lines";
      return new Option(r.name + " · " + source, r.id);
    }));
    byId("limits").textContent = "Ensembl gene IDs · CSV or TSV · " + config.max_mb + " MB max";
    const privacy = "Keep this tab open to download your results. Server copies expire after " +
      config.retention_minutes + " minutes.";
    byId("retention").textContent = "Public or de-identified research data only. Uploads are encrypted in your browser and processed on the research GPU. " + privacy;
    byId("privacy").textContent = privacy;
    setAvailability(config.online);
    byId("requirements").textContent = "Include at least " + count(config.min_genes) + " matched genes per sample. " +
      "The upload limit is " + config.max_samples + " samples and " + config.max_mb + " MB per file.";
    selectReference();
  } catch (error) {
    byId("health").textContent = "GPU status unavailable";
    byId("retention").textContent = "Reference cohorts unavailable";
    announce(error.message + " Reload the page to reconnect.");
    return;
  }
  byId("example").onclick = loadExample;
  byId("demo").onclick = showDemo;
  byId("check").onclick = checkAvailability;
  byId("cancel").onclick = () => byId("confirm").close();
  byId("consent").onclick = submitPrediction;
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
  byId("reference").onchange = selectReference;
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
  byId("retry").onclick = updateJob;
  byId("again").onclick = () => {
    const demo = byId("erase").hidden;
    restoreForm();
    if (!demo) setFile();
    checkAvailability();
  };
  byId("erase").onclick = removeResults;
  byId("inputs").disabled = false;
}

start();
