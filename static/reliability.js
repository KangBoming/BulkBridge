"use strict";

window.BBPerformance = (() => {
  const pageSize = 10;
  const format = new Intl.NumberFormat("en-US");
  const alphabet = new Intl.Collator("en", {numeric: true, sensitivity: "base"});
  let dialog;
  let references;
  let cohort;
  let proteins = [];
  let matches = [];
  let page = 0;
  let requestNumber = 0;
  const field = (name) => dialog.querySelector("#perf-" + name);

  function createDialog() {
    dialog = document.createElement("dialog");
    dialog.id = "bb-performance";
    dialog.setAttribute("aria-labelledby", "perf-title");
    dialog.innerHTML = `
      <div class="perf-head">
        <h2 id="perf-title">Per-protein performance</h2>
        <button type="button" id="perf-close" aria-label="Close performance explorer" autofocus>
          <svg viewBox="0 0 24 24" aria-hidden="true"><path d="m6 6 12 12M6 18 18 6"/></svg>
        </button>
      </div>
      <div class="perf-body">
        <p>Pearson <i>r</i> compares measured protein abundance with pooled tenfold out-of-fold (OOF)
          predictions across held-out samples within the reference cohort. Accuracy in a new cohort may differ.</p>
        <div class="perf-fields">
          <label>Reference cohort<select id="perf-cohort"></select></label>
          <label>Search proteins<input id="perf-search" type="search" placeholder="Symbol or Ensembl ID"
            autocomplete="off" spellcheck="false"></label>
          <label>Sort by<select id="perf-sort">
            <option value="high">Pearson r, highest first</option>
            <option value="low">Pearson r, lowest first</option>
            <option value="name">Gene symbol, A–Z</option>
          </select></label>
        </div>
        <p role="status" id="perf-info"></p>
        <button id="perf-retry" type="button" hidden>Retry</button>
        <div id="perf-data" hidden>
          <p id="perf-note"></p>
          <div class="perf-scroll" tabindex="0" role="region" aria-label="Protein performance table">
            <table>
              <thead><tr>
                <th scope="col">Protein</th>
                <th scope="col">OOF Pearson <i>r</i></th>
                <th scope="col"><i>n</i></th>
              </tr></thead>
              <tbody id="perf-rows"></tbody>
            </table>
          </div>
          <div class="perf-pages">
            <span id="perf-range" role="status"></span>
            <button type="button" id="perf-prev">Previous</button>
            <button type="button" id="perf-next">Next</button>
          </div>
        </div>
      </div>
      <div class="perf-foot">
        <button id="perf-download" type="button" disabled>Download all proteins (TSV)</button>
      </div>`;
    document.body.append(dialog);
    field("close").onclick = () => dialog.close();
    dialog.onclose = () => { if (!dialog.open) requestNumber++; };
    field("cohort").onchange = load;
    field("search").oninput = filter;
    field("sort").onchange = filter;
    field("prev").onclick = () => renderPage(page - 1);
    field("next").onclick = () => renderPage(page + 1);
    field("download").onclick = download;
    field("retry").onclick = () => open(field("cohort").value, field("search").value);
  }

  function loading() {
    field("info").textContent = "Loading protein performance…";
    field("retry").hidden = true;
    field("download").disabled = true;
    field("data").hidden = true;
    field("rows").replaceChildren();
    proteins = [];
    matches = [];
  }

  function reportError() {
    field("info").textContent = "Protein performance is temporarily unavailable.";
    field("retry").hidden = false;
  }

  async function open(cohortId, geneId = "") {
    if (!dialog) createDialog();
    if (!dialog.open) dialog.showModal();
    dialog.querySelector(".perf-body").scrollTop = 0;
    field("search").value = geneId || "";
    field("sort").value = "high";
    field("cohort").replaceChildren();
    loading();
    const call = ++requestNumber;
    try {
      const choices = await window.BBData.references();
      if (call !== requestNumber || !dialog.open) return;
      references = Array.isArray(choices) ? choices : choices.references;
      if (!references.length) throw new Error("Missing reference cohorts");
      const groups = new Map();
      for (const item of references) {
        const label = item.experimental ? "Exploratory references" : "Tenfold OOF available";
        if (!groups.has(label)) {
          const group = document.createElement("optgroup");
          group.label = label;
          groups.set(label, group);
        }
        groups.get(label).append(new Option(item.name, item.id));
      }
      field("cohort").replaceChildren(...groups.values());
      if (references.some((item) => item.id === cohortId)) field("cohort").value = cohortId;
      await load();
    } catch {
      if (call === requestNumber) reportError();
    }
  }

  async function load() {
    const call = ++requestNumber;
    loading();
    try {
      cohort = references.find((item) => item.id === field("cohort").value);
      const metrics = await window.BBData.metrics(cohort.id);
      if (call !== requestNumber || !dialog.open) return;
      proteins = cohort.targets.map((target) => {
        const score = metrics.get(target.id);
        return {id: target.id, symbol: target.symbol || score?.symbol || "", r: score?.r,
          n: score?.n, q2: score?.q2, oofOnly: false};
      });
      const panel = new Set(cohort.targets.map((target) => target.id));
      for (const [id, score] of metrics) {
        if (!panel.has(id) && Number.isFinite(score?.r)) {
          proteins.push({id, symbol: score.symbol || "", r: score.r, n: score.n, q2: score.q2, oofOnly: true});
        }
      }
      const extra = proteins.length - panel.size;
      const scored = proteins.filter((p) => Number.isFinite(p.r)).length;
      const unit = ["procan", "ccle"].includes(cohort.id) ? "cell lines" : "patients";
      const exploratory = cohort.experimental || cohort.id.startsWith("cptac-");
      if (!scored && exploratory) {
        field("info").textContent = "Exploratory cancer reference · " + format.format(panel.size) + " proteins";
        field("note").textContent = "Tenfold OOF performance has not been evaluated for this reference. " +
          "The listed proteins are available for exploratory prediction. Dashes indicate unavailable estimates.";
      } else {
        field("info").textContent = format.format(scored) + " of " + format.format(proteins.length) +
          " proteins have an OOF correlation.";
        field("note").textContent = "n counts distinct " + unit +
          " with both measured and predicted values for each protein. A dash indicates an unavailable value." +
          (extra ? " The " + format.format(extra) + " proteins marked “OOF only” were evaluated in cross-validation " +
            "and are unavailable for prediction with the full reference. Search “OOF only” to list them." : "");
      }
      field("sort").querySelectorAll('option[value="low"], option[value="high"]').forEach((option) => {
        option.disabled = !scored;
      });
      if (!scored) field("sort").value = "name";
      field("data").hidden = false;
      field("download").disabled = false;
      filter();
    } catch {
      if (call === requestNumber) reportError();
    }
  }

  function filter() {
    if (!proteins.length) return;
    const query = field("search").value.trim().toUpperCase();
    matches = proteins.filter((p) => p.symbol.toUpperCase().includes(query) || p.id.toUpperCase().includes(query) ||
      (p.oofOnly && query === "OOF ONLY"));
    const sort = field("sort").value;
    matches.sort((a, b) => {
      if (sort !== "name") {
        const missing = Number.isFinite(b.r) - Number.isFinite(a.r);
        if (missing) return missing;
        if (Number.isFinite(a.r) && a.r !== b.r) return sort === "high" ? b.r - a.r : a.r - b.r;
      }
      return alphabet.compare(a.symbol || a.id, b.symbol || b.id) || a.id.localeCompare(b.id);
    });
    renderPage(0);
  }

  function renderPage(index) {
    page = index;
    const start = page * pageSize;
    const end = Math.min(start + pageSize, matches.length);
    const body = field("rows");
    body.replaceChildren();
    for (const item of matches.slice(start, end)) {
      const row = body.insertRow();
      const name = row.insertCell();
      name.textContent = item.symbol || item.id;
      if (item.symbol) {
        const gene = document.createElement("small");
        gene.textContent = item.id;
        name.append(gene);
      }
      if (item.oofOnly) {
        const marker = document.createElement("span");
        marker.className = "perf-oof-only";
        marker.textContent = "OOF only";
        name.append(marker);
      }
      const metric = row.insertCell();
      if (Number.isFinite(item.r)) {
        const scale = document.createElement("span");
        scale.className = "perf-scale";
        scale.setAttribute("aria-hidden", "true");
        const bar = document.createElement("span");
        if (item.r < 0) bar.className = "perf-negative";
        bar.style.width = 50 * Math.min(1, Math.abs(item.r)) + "%";
        scale.append(bar);
        const value = document.createElement("span");
        value.textContent = item.r.toFixed(3);
        metric.append(scale, value);
      } else {
        metric.textContent = "–";
      }
      row.insertCell().textContent = Number.isFinite(item.n) ? format.format(item.n) : "–";
    }
    dialog.querySelector(".perf-scroll").scrollTop = 0;
    field("range").textContent = matches.length ?
      format.format(start + 1) + "–" + format.format(end) + " of " + format.format(matches.length) :
      "No matching proteins";
    field("prev").disabled = start === 0;
    field("next").disabled = end === matches.length;
    field("prev").hidden = field("next").hidden = matches.length <= pageSize;
  }

  function download() {
    const includeQ2 = proteins.some((p) => Number.isFinite(p.q2));
    const columns = ["reference", "gene_id", "symbol", "oof_pearson_r", "n_distinct_identities"];
    if (includeQ2) columns.push("oof_q2");
    columns.push("in_prediction_panel");
    const lines = [columns.join("\t")];
    const number = (value) => Number.isFinite(value) ? value : "NA";
    for (const p of proteins) {
      const row = [cohort.id, p.id, p.symbol, number(p.r), number(p.n)];
      if (includeQ2) row.push(number(p.q2));
      row.push(p.oofOnly ? "no" : "yes");
      lines.push(row.join("\t"));
    }
    const link = document.createElement("a");
    link.download = "bulkbridge-" + cohort.id + "-oof-performance.tsv";
    link.href = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], {
      type: "text/tab-separated-values;charset=utf-8"
    }));
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(link.href), 10000);
  }

  return {open};
})();
