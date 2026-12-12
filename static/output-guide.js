"use strict";

// Read the same two public synthetic profiles as the predictor's example.
(async () => {
  const el = id => document.getElementById(id);
  const selection = el("example-protein");
  const buttons = Array.from(el("modes").querySelectorAll("button"));
  const bars = document.querySelectorAll(".track i");
  const unit = v => Math.abs(v) < .0005 ? "0.000" : (v > 0 ? "+" : "−") + Math.abs(v).toFixed(3);
  let mode = "raw";
  try {
    const response = await fetch("./example/procan.json", {credentials:"omit", redirect:"error", mode:"same-origin"});
    if (!response.ok) return;
    const data = await response.json();
    if (data.reference !== "procan" || data.samples.join(",") !== "Example_1,Example_2") return;
    const targets = data.results.filter(t => t.values.length === 2 && t.values.every(Number.isFinite));
    if (!targets.some(t => t.symbol==="G6PD")) return;
    targets.sort((a,b) => a.symbol.localeCompare(b.symbol));
    for (const row of targets) selection.add(new Option(row.symbol,row.id));
    selection.value = targets.find(row=>row.symbol==="G6PD").id;

    function update() {
      const {symbol,values:[a,b]} = targets[selection.selectedIndex];
      const base = mode==="raw" ? 0 : mode==="center" ? (a+b)/2 : a;
      const values = [a-base,b-base];
      const limit = Math.max(0.5, Math.ceil(Math.max(Math.abs(a),Math.abs(b),Math.abs(b-a))*2)/2);
      const title = mode==="raw" ? "Reference z score" : mode==="center" ?
        "Δz from the two-sample mean" : "Δz from Example_1";
      el("chart-title").textContent = symbol + " · " + title;
      for (const button of buttons) button.setAttribute("aria-pressed", String(button.dataset.value===mode));
      for (const [i,v] of values.entries()) {
        bars[i].classList.toggle("lower",v<0);
        bars[i].style.width = (50*Math.abs(v)/limit)+"%";
        el(i===0?"score-a":"score-b").textContent = unit(v);
      }
      el("left-limit").textContent = "−"+limit;
      el("right-limit").textContent = "+"+limit;
      const raw = "The original scores are "+unit(a)+" and "+unit(b)+". ";
      const delta = Math.abs(b-a)<.0005 ? "The two predictions are equal to three decimal places." :
        "Example_2 is "+Math.abs(b-a).toFixed(3)+" reference SD "+(b<a?"lower":"higher")+" than Example_1.";
      let reading;
      if (mode==="raw") {
        const side = Math.min(a,b)>0 ? "Both samples are above " : Math.max(a,b)<0 ?
          "Both samples are below " : "The samples lie on opposite sides of ";
        reading=side+"the ProCan mean for "+symbol+". "+delta;
      } else if (mode==="center") {
        reading=raw+"Subtract their mean ("+unit(base)+") from each score. Zero now marks the average prediction for these samples. The distance between them stays the same.";
      } else {
        reading=raw+"Example_1 sets the baseline at zero. "+delta+" This difference is in standard deviations and cannot be read as a fold change.";
      }
      el("reading").textContent=reading;
    }
    selection.onchange=update;
    for (const button of buttons) button.onclick=()=>{ mode=button.dataset.value; update(); };
    update();
    el("demo-backup").hidden=true;
    el("demo-live").hidden=false;
  } catch {
    // Keep the worked example visible if the example file is unavailable.
    el("demo-live").hidden=true;
    el("demo-backup").hidden=false;
  }
})();
