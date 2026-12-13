"use strict";

// All per-query computations and exports stay in the browser.
(() => {
  const $ = (name) => document.getElementById(name);
  const make = (tag, txt, cls="") => {
    const out = document.createElement(tag);
    if (txt != null) out.textContent = txt;
    out.className = cls;
    return out;
  };
  const label = row => row.symbol || row.id;
  const sign = (v, digits=3) => Number.isFinite(v) ?
    (v >= 0.5 * 10**-digits ? "+" : "") + (Math.abs(v)<0.5*10**-digits ? 0 : v).toFixed(digits) : "NA";
  const number = n => n.toLocaleString("en-US");
  const safe = str => String(str).replace(/[&<>"']/g,ch=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&apos;"})[ch]);
  const cache = new Map();
  const bundled = new Set(["procan","ccle","fudan-icca"]);
  const period = 300000;
  const bucket = () => Math.floor(Date.now()/period);
  const localFile = path => fetch("./static/"+path, {mode:"same-origin",redirect:"error"});
  let currentIndex, indexBucket, lastUpdate=bucket();
  let loaded, sampleMode, rows = [], filtered = [], visible = [], pg=0, metrics=new Map(), scale=1, generation=0;
  const size = 20;
  // Only the hosted page includes transport.js. Local sessions read same-origin files.
  async function readIndex(key) {
    const response=await (window.BBPublic ? BBPublic.validationIndex(key) :
      localFile("validation/index.json?v="+key));
    if(!response.ok) throw Error("Validation status unavailable.");
    const index=await response.json();
    if(index.version!==1 || !index.cohorts) throw Error("Invalid validation index.");
    return index.cohorts;
  }
  async function validationStatus(cohort) {
    if(bundled.has(cohort)) return {status:"complete"};
    if(!config?.references.some(r=>r.id===cohort) || !/^[a-z0-9][a-z0-9_-]*$/.test(cohort))
      return {status:"unavailable"};
    const key=bucket();
    if(indexBucket!==key){
      indexBucket=key;
      currentIndex=readIndex(key);
    }
    const entry=(await currentIndex)[cohort];
    if(entry?.status==="queued" || entry?.status==="running") return {status:entry.status};
    if(entry?.status!=="complete") return {status:"unavailable"};
    if(!/^[a-f0-9]{64}$/.test(entry.sha256) ||
       !Number.isInteger(entry.n_scored) || entry.n_scored<=0 ||
       !Number.isInteger(entry.n_targets) || entry.n_targets<=0)
      throw Error("Incomplete validation metadata.");
    return entry;
  }
  async function readTable(cohort,digest) {
    const response=await (!digest ? localFile("oof-"+cohort+".tsv") :
      window.BBPublic ? BBPublic.validationTable(cohort,digest) :
      localFile("validation/"+cohort+".tsv?sha="+digest));
    if(!response.ok) throw Error("Validation table unavailable.");
    const buffer=await response.arrayBuffer();
    if(digest){
      const sha=await crypto.subtle.digest("SHA-256",buffer);
      const hex=Array.from(new Uint8Array(sha),b=>b.toString(16).padStart(2,"0")).join("");
      if(hex!==digest) throw Error("Incorrect validation file.");
    }
    const lines=new TextDecoder().decode(buffer).trimEnd().split(/\r?\n/);
    if(lines.shift()!=="gene_id\tn\tpearson_r\tq2\tsymbol") throw Error("Unexpected performance table.");
    const result=new Map();
    for(const line of lines){
      const [id,n,r,q2,symbol]=line.split("\t");
      if(!id || !r || !Number.isFinite(+r) || !Number.isInteger(+n) || !(+n>0) || Math.abs(+r)>1 || result.has(id))
        throw Error("Invalid validation data.");
      result.set(id,{symbol,n:+n,r:+r,q2:q2 && Number.isFinite(+q2) ? +q2 : null});
    }
    return result;
  }
  async function performanceFor(cohort) {
    try {
      const info=await validationStatus(cohort);
      if(info.status!=="complete"){
        cache.delete(cohort);
        return {...info,metrics:new Map()};
      }
      const digest=info.sha256;
      if(!cache.has(cohort) || cache.get(cohort).digest!==digest){
        const promise=readTable(cohort,digest).catch(err=>{
          if(cache.get(cohort)?.promise===promise) cache.delete(cohort);
          throw err;
        });
        cache.set(cohort,{digest,promise});
      }
      const scores=await cache.get(cohort).promise;
      if(!scores.size || (digest && scores.size!==info.n_scored)) throw Error("Incomplete validation table.");
      return {status:"complete",metrics:scores};
    } catch {
      return {status:"unavailable",failed:true,metrics:new Map()};
    }
  }
  function describe(info) {
    if(info.status==="complete") return "Tenfold OOF validation complete.";
    if(info.status==="queued") return "Tenfold OOF validation queued.";
    if(info.status==="running") return "Tenfold OOF validation in progress.";
    return info.failed ? "Tenfold OOF data could not be verified." : "Tenfold OOF validation unavailable.";
  }
  function group(cohort) {
    if(["procan","ccle","nci60"].includes(cohort)) return "Cancer cell lines";
    if(["hipsci-ipsc","kopajtich-fibroblast"].includes(cohort)) return "Other cultured cells";
    if(cohort.endsWith("-nat")) return "Tumor-adjacent tissues";
    return "Cancer patients";
  }
  function caution(reference) {
    if(reference?.id==="nci60") return " These 60 profiles represent 57 donor groups. Estimates may be unstable.";
    return reference && reference.samples<60 ?
      " Small reference cohort (n = "+number(reference.samples)+"). Correlations may be unstable." : "";
  }
  function refreshValidation(){
    if(document.hidden || lastUpdate===bucket())return;
    lastUpdate=bucket();
    window.dispatchEvent(new Event("bb-validation-refresh"));
  }
  document.addEventListener("visibilitychange",refreshValidation);
  window.addEventListener("pageshow",refreshValidation);
  setInterval(refreshValidation,period);
  window.BBData = {
    references:()=>config?.references||[], group, caution, bundled:id=>bundled.has(id),
    performance:performanceFor, describe, validationStatus,
    metrics:async cohort=>(await performanceFor(cohort)).metrics,
    retry:()=>{indexBucket=undefined; window.dispatchEvent(new Event("bb-validation-refresh"));}
  };
  function lookup(cohort,gene) {
    if(window.BBPerformance) window.BBPerformance.open(cohort,gene);
  }
  $("performance-open").onclick = () => lookup(loaded?.reference||$("reference").value||"procan");
  function metricButton(row) {
    const m=metrics.get(row.id);
    if(!m) {
      const absent=make("span","—","bb-na");
      absent.title="No matched tenfold out-of-fold estimate.";
      return absent;
    }
    const b=make("button",m.r.toFixed(3),"bb-metric");
    b.type="button";
    b.title="Within-reference Pearson r for "+label(row)+" · n = "+number(m.n)+" · View performance";
    b.setAttribute("aria-label",b.title+" · "+m.r.toFixed(3));
    const cohort=loaded.reference;
    b.onclick=()=>lookup(cohort,row.id);
    return b;
  }
  function explain(info) {
    const note=$("oof-note");
    const known=rows.filter(row=>metrics.has(row.id)).length;
    note.textContent=describe(info)+(info.status==="complete" ?
      " OOF r measures how well each protein’s predictions track measured abundance across held-out reference samples. It cannot tell you the error for a particular sample." +
      (known<rows.length ? " A dash indicates no matched estimate." : "") :
      " Dashes indicate missing estimates. Only complete within-reference results are shown. Treat these predictions as exploratory.")+
      caution(config.references.find(r=>r.id===loaded.reference));
  }
  function color(v) {
    if(!Number.isFinite(v)) return ["#e5eaec","#637782"];
    const t=Math.min(Math.abs(v)/scale,1);
    const palette=v<0?[[249,249,246],[151,194,215],[39,92,135]]:[[249,249,246],[240,171,133],[180,62,45]];
    const idx=t<.5?0:1;
    const rgb=palette[idx].map((x,k)=>Math.round(x+(palette[idx+1][k]-x)*(t*2-idx)));
    return ["rgb("+rgb.join(",")+")",t>.76?"#fff":"#162e3d"];
  }
  function modeText(){
    const mode=$("heat-scale").value;
    if(mode==="raw")return "Reference z score";
    if(mode==="center")return "Δz from each protein’s mean across these samples";
    return "Δz from "+loaded.samples[+mode];
  }
  function rescale(){
    const mode=$("heat-scale").value;
    let max=0;
    for(const row of rows){
      const base=mode==="raw"?0:mode==="center"?row.mean:row.values[+mode];
      row.scores=row.values.map(v=>Number.isFinite(v)&&Number.isFinite(base)?v-base:null);
      for(const v of row.scores) if(Number.isFinite(v)) max=Math.max(max,Math.abs(v));
    }
    const step=max>2?.5:max>.5?.25:max>.1?.05:max>.01?.01:.001;
    scale=$("heat-limit").value==="auto"?Math.max(step,Math.ceil(max/step)*step):+$("heat-limit").value;
    const edge=String(+scale.toFixed(4));
    $("heat-min").textContent="−"+edge;
    $("heat-max").textContent="+"+edge;
    $("heat-caption").textContent=modeText();
    $("heat-description").textContent=mode==="raw"?
      "Blue indicates a prediction below the reference mean for that protein. Red indicates a prediction above it." :
      mode==="center" ?
      "Each row is centered on its mean across the submitted samples. Blue is below that mean and red is above it. Units remain reference standard deviations." :
      "Each cell shows the sample’s z score minus the selected baseline score for the same protein. Blue indicates lower predicted abundance and red indicates higher predicted abundance.";
    $("heat-clipped").hidden=scale>=max;
    render();
  }
  function sortAndFilter(){
    const term=$("heat-query").value.trim().toUpperCase().split(/[\s,;]+/).filter(Boolean);
    const sort=$("heat-order").value;
    filtered=rows.filter(r=>!term.length||term.some(t=>label(r).toUpperCase().includes(t)||r.id.toUpperCase().includes(t)));
    const alpha=(a,b)=>label(a).localeCompare(label(b));
    if(sort==="name")filtered.sort(alpha);
    if(sort==="variation")filtered.sort((a,b)=>b.range-a.range||alpha(a,b));
    if(sort==="oof")filtered.sort((a,b)=>(metrics.get(b.id)?.r??-2)-(metrics.get(a.id)?.r??-2)||alpha(a,b));
    pg=0;
    render();
  }
  function render(){
    if(!loaded||sampleMode)return;
    const start=pg*size;
    visible=filtered.slice(start,start+size);
    $("heat-count").textContent=!visible.length?"No matching proteins":
      number(start+1)+"–"+number(start+visible.length)+" of "+number(filtered.length)+" proteins";
    $("heat-prev").disabled=pg===0;
    $("heat-next").disabled=start+size>=filtered.length;
    $("heat-prev").hidden=$("heat-next").hidden=filtered.length<=size;
    $("heat-export").disabled=$("heat-svg").disabled=!visible.length;
    const table=$("heat-table");
    table.style.setProperty("--columns",String(loaded.samples.length));
    const body=table.querySelector("tbody");
    const frag=document.createDocumentFragment();
    for(const row of visible){
      const tr=make("tr");
      const name=make("th",label(row));
      name.scope="row";
      name.title=label(row)+" · "+row.id;
      tr.append(name);
      const oof=make("td",null,"bb-oof");
      oof.append(metricButton(row));
      tr.append(oof);
      row.scores.forEach((score,i)=>{
        const [bg,fg]=color(score);
        const cell=make("td",sign(score,scale<=.1?3:2),"bb-value");
        cell.style.background=bg;
        cell.style.color=fg;
        cell.title=label(row)+" · "+loaded.samples[i]+" · z = "+sign(row.values[i],4)+
          ($("heat-scale").value==="raw"?"":" · Δz = "+sign(score,4));
        cell.setAttribute("aria-label",cell.title);
        cell.dataset.column=String(i);
        cell.tabIndex=tr.children.length===2 && row===visible[0] ? 0 : -1;
        tr.append(cell);
      });
      frag.append(tr);
    }
    body.replaceChildren(frag);
    $("heat-scroll").hidden=!visible.length;
    $("heat-inspect").hidden=!visible.length;
    $("heat-inspect").textContent="Select a cell to compare its prediction with measured reference scores.";
    const picked=BBRange.heatPage(visible);
    if(picked) {
      const cell=body.rows[picked.row]?.cells[picked.col+2];
      if(cell)inspect(cell);
    }
  }
  function inspect(cell) {
    if (!cell) return;
    const table=$("heat-table");
    for(const prior of table.querySelectorAll(".bb-value[tabindex='0']")){
      prior.tabIndex=-1;
      prior.classList.remove("inspected");
    }
    cell.classList.add("inspected");
    cell.tabIndex=0;
    const row=visible[cell.parentElement.sectionRowIndex], i=Number(cell.dataset.column);
    BBRange.pickHeat(row,i);
    const v=row.values[i], score=row.scores[i], mode=$("heat-scale").value;
    const name=label(row)+" in "+loaded.samples[i];
    const out=$("heat-inspect");
    if(!Number.isFinite(v) || !Number.isFinite(score)){
      out.textContent="No value is available for "+name+" in this view.";
      return;
    }
    const delta=(x,baseline)=>Math.abs(x)<.00005 ?
      "matches "+baseline+" to four decimal places" :
      "is "+Math.abs(x).toFixed(4)+" SD "+(x<0?"below ":"above ")+baseline;
    const baseline=mode==="center" ? "the mean across your samples" : "the prediction for "+loaded.samples[+mode];
    const note=mode==="raw" ? "The prediction "+delta(v,"this protein’s reference mean")+"." :
      "The prediction "+delta(score,baseline)+" (Δz = "+sign(score,4)+").";
    out.replaceChildren(make("strong",name+" · z = "+sign(v,4)+". "),note);
  }
  function moveCell(event) {
    const cell=event.target.closest(".bb-value");
    const dir={ArrowRight:[0,1],ArrowLeft:[0,-1],ArrowUp:[-1,0],ArrowDown:[1,0]}[event.key];
    if(!cell || !dir)return;
    event.preventDefault();
    const next=$("heat-table").tBodies[0].rows[cell.parentElement.sectionRowIndex+dir[0]]?.cells[cell.cellIndex+dir[1]];
    if(next?.matches(".bb-value"))next.focus();
  }
  function choose(single){
    sampleMode=single;
    BBRange.switchView(single);
    $("single-view").hidden=!single;
    $("heat-view").hidden=single;
    $("single-mode").setAttribute("aria-pressed",String(single));
    $("heat-mode").setAttribute("aria-pressed",String(!single));
    if(!single)render();
  }
  function save(text,mime,suffix) {
    const blob=URL.createObjectURL(new Blob([text],{type:mime+";charset=utf-8"}));
    const a=document.createElement("a");
    a.download="bulkbridge-"+loaded.reference+"-"+suffix;
    a.href=blob;
    a.click();
    setTimeout(()=>URL.revokeObjectURL(blob),20000);
  }
  function exportTable(){
    const unit=$("heat-scale").value;
    const baseline=unit==="raw"?"reference_z":unit==="center"?"delta_z_from_mean":"delta_z_from_"+loaded.samples[+unit];
    const data=[["gene_id","symbol","oof_pearson_r","oof_n","metric",...loaded.samples]];
    for(const r of filtered){
      const m=metrics.get(r.id);
      data.push([r.id,r.symbol,m?.r??"NA",m?.n??"NA",baseline,...r.scores.map(v=>v??"NA")]);
    }
    save(data.map(row=>row.join("\t")).join("\n")+"\n","text/tab-separated-values","comparison.tsv");
  }
  function exportSVG(){
    const names=loaded.samples;
    const cell=Math.max(names.length<=4?115:76,...names.map(n=>n.length*9+14));
    const left=Math.max(178,...visible.map(r=>label(r).length*10+95)), top=88, dy=29;
    const width=Math.max(650,cell*names.length+left+22), height=top+dy*visible.length+82;
    const text=(x,y,txt,anchor="start",weight=400,c="#203445",size=13)=>
      '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="'+size+'" font-weight="'+weight+'" fill="'+c+'">'+safe(txt)+'</text>';
    const rect=(x,y,w,h,c)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+c+'"/>';
    const ref=config.references.find(r=>r.id===loaded.reference);
    const parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+width+' '+height+'" width="'+width+'" height="'+height+'" font-family="Arial, sans-serif">',
      rect(0,0,width,height,"white"),text(19,26,"BulkBridge · "+(ref?.name||loaded.reference)+" · "+names.length+" samples","start",700,"#193247",16),
      text(19,48,modeText()),text(19,76,"Protein","start",700),text(left-43,76,"OOF r","middle",700)];
    names.forEach((n,j)=>parts.push(text(left+cell*(j+.5),76,n,"middle",700)));
    visible.forEach((r,i)=>{
      const y=top+dy*i;
      parts.push(text(19,y+19,label(r),"start",700),text(left-43,y+19,metrics.get(r.id)?.r.toFixed(3)??"—","middle"));
      r.scores.forEach((s,j)=>{
        const [bg,fg]=color(s);
        parts.push(rect(left+j*cell,y,cell-1,dy-1,bg),text(left+cell*(j+.5),y+19,sign(s,3),"middle",400,fg));
      });
    });
    for(let i=0;i<180;i++)parts.push(rect(84+i,height-57,1.04,10,color(scale*(i/89.5-1))[0]));
    parts.push(text(77,height-47, "−"+(+scale.toFixed(4)),"end"),text(274,height-47,"+"+(+scale.toFixed(4))),
      text(width-22,height-47,$("heat-count").textContent,"end"),text(19,height-18,"OOF r · Pearson correlation across held-out samples in this reference. — Unavailable.","start",400,"#526878",12),"</svg>");
    save(parts.join(""),"image/svg+xml","heatmap-"+(pg+1)+".svg");
  }
  function clear(){
    BBRange.clear();
    generation++;
    rows=[]; visible=[]; filtered=[]; loaded=undefined;metrics=new Map();pg=0;
    $("heat-head").replaceChildren();
    $("heat-table").querySelector("tbody").replaceChildren();
    $("heat-query").value="";
    $("heat-inspect").textContent=$("heat-caption").textContent="";
    $("heat-scale").replaceChildren();
  }
  function mount(data){
    clear();
    loaded=data;
    BBRange.mount(data);
    const multiple=data.samples.length>1;
    $("bb-views").hidden=!multiple;
    $("compare-hint").hidden=multiple;
    $("heat-scale").replaceChildren(new Option("Reference z score","raw"),new Option("Center on sample mean","center"),
      ...data.samples.map((s,i)=>new Option("Subtract "+s,String(i))));
    $("heat-limit").value="auto";
    $("heat-order").value="variation";
    $("heat-order").querySelector('[value="oof"]').disabled=true;
    $("heat-head").replaceChildren(...["Protein","OOF r",...data.samples].map(s=>{
      const col=make("th",s);col.scope="col";col.title=s;return col;
    }));
    rows=data.results.map(r=>{
      const v=r.values.filter(Number.isFinite);
      return {...r,mean:v.length?v.reduce((a,b)=>a+b,0)/v.length:null,range:v.length?Math.max(...v)-Math.min(...v):0};
    });
    $("oof-note").textContent="Loading tenfold out-of-fold performance…";
    choose(!multiple);
    rescale();
    sortAndFilter();
    loadScores();
  }
  async function loadScores(){
    const active=++generation;
    const info=await performanceFor(loaded.reference);
    if(active!==generation)return;
    const changed=metrics!==info.metrics;
    metrics=info.metrics;
    explain(info);
    if(!changed)return;
    const order=$("heat-order");
    order.querySelector('[value="oof"]').disabled=!metrics.size;
    refreshTable();
    if(order.value==="oof"){
      if(!metrics.size)order.value="variation";
      sortAndFilter();
    } else render();
  }
  window.addEventListener("bb-validation-refresh",()=>{
    if(loaded && !bundled.has(loaded.reference))loadScores();
  });
  function refreshTable(){
    $("scores").querySelectorAll("[data-target]").forEach(cell=>cell.replaceChildren(metricButton({id:cell.dataset.target,symbol:cell.dataset.symbol})));
  }
  $("heat-mode").onclick=()=>choose(false);
  $("single-mode").onclick=()=>choose(true);
  $("heat-order").onchange=$("heat-query").oninput=sortAndFilter;
  $("heat-scale").onchange=$("heat-limit").onchange=rescale;
  $("heat-prev").onclick=()=>{pg--;render();};
  $("heat-next").onclick=()=>{pg++;render();};
  $("heat-export").onclick=exportTable;
  $("heat-svg").onclick=exportSVG;
  $("heat-table").addEventListener("focusin",e=>inspect(e.target.closest(".bb-value")));
  $("heat-table").addEventListener("click",e=>{
    const cell=e.target.closest(".bb-value");
    if(cell && !cell.classList.contains("inspected"))inspect(cell);
  });
  $("heat-table").onkeydown=moveCell;
  window.BBCompare={mount,clear,lookup,cell(row){
    const cell=make("td",null,"bb-oof");
    cell.dataset.target=row.id;
    cell.dataset.symbol=row.symbol||"";
    cell.append(metricButton(row));
    return cell;
  }};
})();
