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
  const available = new Set(["procan","ccle","fudan-icca"]);
  let loaded, sampleMode, rows = [], filtered = [], visible = [], pg=0, metrics=new Map(), scale=1, generation=0;
  const size = 20;
  function fetchMetrics(cohort) {
    if(!available.has(cohort)) return Promise.resolve(new Map());
    if(!cache.has(cohort)){
      const p=fetch("./static/oof-"+cohort+".tsv").then(async res=>{
        if(!res.ok) throw Error("Unable to load the performance table.");
        const lines=(await res.text()).trim().split(/\r?\n/);
        if(lines.shift()!=="gene_id\tn\tpearson_r\tq2\tsymbol") throw Error("Unexpected performance table.");
        const result=new Map();
        for(const line of lines){
          const [id,n,r,q2,symbol]=line.split("\t");
          if(!id || !r || !n || !Number.isFinite(+r) || !(+n>0) || Math.abs(+r)>1 || result.has(id))
            throw Error("Invalid validation data.");
          result.set(id,{symbol,n:+n,r:+r,q2:q2 && Number.isFinite(+q2) ? +q2 : null});
        }
        return result;
      }).catch(err=>{cache.delete(cohort);throw err;});
      cache.set(cohort,p);
    }
    return cache.get(cohort);
  }
  window.BBData = {references:()=>config?.references||[],metrics:fetchMetrics};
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
  function explain(failed=false) {
    const note=$("oof-note");
    const known=rows.filter(row=>metrics.has(row.id)).length;
    note.textContent=failed ? "Performance table unavailable. Reload to retry." :
      !available.has(loaded.reference) ? "Exploratory reference. Tenfold OOF performance has not been evaluated for this panel." :
      "OOF r is the Pearson correlation across held-out samples in this reference using tenfold cross-validation. Accuracy in a new cohort may differ." +
      (known<rows.length ? " A dash indicates no matched estimate." : "");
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
      "Each row compares one protein across samples. Zero is the mean of that protein in the training reference.":
      "Values are differences in reference standard deviations. Positive values indicate higher predicted abundance than the selected baseline.";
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
        tr.append(cell);
      });
      frag.append(tr);
    }
    body.replaceChildren(frag);
    $("heat-scroll").hidden=!visible.length;
    $("heat-inspect").textContent="Select a cell to inspect its value.";
  }
  function inspect(event) {
    const cell=event.target.closest(".bb-value");
    if(cell)$("heat-inspect").textContent=cell.title;
  }
  function choose(single){
    sampleMode=single;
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
      rect(0,0,width,height,"white"),text(19,26,"BulkBridge · "+ref.name+" · "+names.length+" samples","start",700,"#193247",16),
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
    const active=++generation;
    loaded=data;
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
    fetchMetrics(data.reference).then(m=>{
      if(active!==generation)return;
      metrics=m;
      $("heat-order").querySelector('[value="oof"]').disabled=!m.size;
      explain();
      refreshTable();render();
    }).catch(()=>{if(active===generation)explain(true);});
  }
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
  $("heat-table").onclick=$("heat-table").onmouseover=inspect;
  window.BBCompare={mount,clear,lookup,cell(row){
    const cell=make("td",null,"bb-oof");
    cell.dataset.target=row.id;
    cell.dataset.symbol=row.symbol||"";
    cell.append(metricButton(row));
    return cell;
  }};
})();
