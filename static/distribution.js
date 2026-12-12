"use strict";

// No query identifiers or prediction values leave the browser for this comparison.
window.BBRange = (() => {
  const $ = id => document.getElementById(id);
  const plot = $("reference-plot");
  const fmt = z => Number.isFinite(z) ?
    (Math.abs(z)<.0005 ? "0.000" : (z>0?"+":"−")+Math.abs(z).toFixed(3)) : "—";
  const points=[10,25,50,75,90];
  let data, cohort, table, loading, request=0, single=false;
  let heat, page=[], singleId, sampleIndex=0;
  const cache=new Map();

  async function read(ref) {
    const key=ref.id;
    const index=await BBPublic.distributionIndex(Math.floor(Date.now()/300000));
    if(!index.ok)throw Error("No reference index");
    const manifest=await index.json(), info=manifest.cohorts?.[key];
    if(manifest.version!==1 || !info || info.n_profiles!==ref.samples ||
       info.n_targets!==ref.targets.length || !Number.isInteger(info.n_identities) ||
       info.n_identities>ref.samples || info.n_identities<20) throw Error("Unmatched reference");
    const response=await BBPublic.distributionTable(key,info.sha256);
    if(!response.ok)throw Error("No reference scores");
    const buffer=await response.arrayBuffer();
    const digest=new Uint8Array(await crypto.subtle.digest("SHA-256",buffer));
    if(Array.from(digest,v=>v.toString(16).padStart(2,"0")).join("")!==info.sha256)
      throw Error("Reference integrity check failed");
    const lines=new TextDecoder().decode(buffer).trimEnd().split(/\r?\n/);
    const panel=new Set(ref.targets.map(t=>t.id));
    if(lines.shift()!=="gene_id\tn\tp10\tp25\tp50\tp75\tp90" || lines.length!==info.n_targets)
      throw Error("Missing reference proteins");
    const result=new Map();
    for(const line of lines){
      const [id,count,...values]=line.split("\t");
      const n=Number(count), q=values.map(Number);
      if(!panel.has(id) || result.has(id) || !Number.isInteger(n) || n<20 || n>info.n_identities ||
        q.length!==5 || q.some((x,i)=>values[i]==="" || !Number.isFinite(x) || (i && x<q[i-1])))
        throw Error("Invalid reference data");
      result.set(id,{n,q});
    }
    return result;
  }

  function position(z,q){
    if(!Number.isFinite(z)|| !q)return {label:"—",detail:"No comparison available"};
    // Report bands rather than inferring exact ranks from five rounded quantiles.
    const x=Math.round(z*1000);
    const close=points.filter((p,i)=>x===Math.round(q[i]*1000));
    if(close.length){
      const tag="P"+close[0]+(close.length>1?"–P"+close[close.length-1]:"");
      return {label:"≈"+tag,detail:"near "+tag};
    }
    const i=q.findIndex(v=>z<v);
    if(i<0)return {label:">P90",detail:"above the 90th percentile"};
    if(!i)return {label:"<P10",detail:"below the 10th percentile"};
    return {label:"P"+points[i-1]+"–P"+points[i],detail:"between the "+points[i-1]+"th and "+points[i]+"th percentiles"};
  }

  function clear(){
    request++;
    data=cohort=heat=table=singleId=undefined;
    page=[]; sampleIndex=0; single=false;
    plot.hidden=true;
    $("dist-summary").replaceChildren();
    $("dist-title").replaceChildren();
    $("dist-chart").removeAttribute("aria-label");
    $("dist-save").disabled=true;
  }
  function mount(results){
    data=results;
    cohort=BBData.references().find(r=>r.id===results.reference);
    if(cohort)load();
  }
  async function load(){
    const serial=++request;
    loading=true;
    paint();
    try {
      const ref=cohort;
      const records=cache.get(ref.id)||await read(ref);
      if(!data || request!==serial)return;
      if(!cache.has(ref.id) && cache.size>=3)cache.delete(cache.keys().next().value);
      cache.set(ref.id,records);
      table=records;
    } catch {
      if(request!==serial)return;
      table=undefined;
    }
    loading=false;
    ranks();
    paint();
  }
  function switchView(useSingle){
    single=useSingle;
    $(single?"single-reference":"heat-reference").append(plot);
    paint();
  }
  function heatPage(visible){
    if(!visible.length){ heat=undefined; paint(); return; }
    const chosen=visible.findIndex(row=>row.id===heat?.protein.id);
    return {row:Math.max(0,chosen),col:heat?.col??0};
  }
  function pickHeat(row,col){
    heat={protein:row,col};
    if(!single)paint();
  }
  function singlePage(rows,i){
    page=rows;
    sampleIndex=i;
    if(!rows.some(row=>row.id===singleId))singleId=rows[0]?.id;
    ranks();
    if(single)paint();
  }
  function pickSingle(id){
    singleId=id;
    ranks();
    paint();
    if(!plot.hidden && plot.getBoundingClientRect().top<0)plot.scrollIntoView({block:"nearest"});
  }
  function ranks(){
    const rows=$("scores").rows;
    for(let i=0;i<page.length;i++){
      const button=rows[i]?.querySelector(".dist-target");
      if(!button)continue;
      const item=page[i], active=item.id===singleId;
      button.setAttribute("aria-pressed",String(active));
      rows[i].classList.toggle("dist-active",active);
      const band=position(item.values[sampleIndex],table?.get(item.id)?.q);
      const cell=rows[i].querySelector(".dist-rank");
      cell.textContent=band.label;
      cell.title=band.detail;
    }
  }

  function draw(record,z,protein){
    const [lo,q1,mid,q3,hi]=record.q;
    const edge=Math.max(1.5, Math.ceil(2*(Math.max(Math.abs(lo),Math.abs(hi),Math.abs(z))+.08))/2);
    const place=x=>(50+x*50/edge)+"%";
    for (const [id,left,right] of [["outer",lo,hi],["inner",q1,q3],["mid",mid],["dot",z]]){
      const bar=$("dist-"+id);
      bar.style.left=place(left);
      if(right!==undefined)bar.style.width=((right-left)*50/edge)+"%";
    }
    $("dist-lo").textContent="−"+edge;
    $("dist-hi").textContent="+"+edge;
    $("dist-chart").setAttribute("aria-label",protein+" prediction "+fmt(z)+
      ". Measured median "+fmt(mid)+", middle 50% from "+fmt(q1)+" to "+fmt(q3)+
      ", middle 80% from "+fmt(lo)+" to "+fmt(hi)+".");
    $("dist-quantiles").querySelectorAll("dd").forEach((v,i)=>v.textContent=fmt(record.q[i]));
  }

  function paint(){
    const target=single ? page.find(row=>row.id===singleId) : heat?.protein;
    const col=single?sampleIndex:heat?.col;
    plot.hidden=!target || !data || !cohort;
    if(plot.hidden)return;
    const stats=table?.get(target.id);
    const z=target.values[col];
    const name=target.symbol||target.id, who=data.samples[col];
    const available=stats && Number.isFinite(z);
    $("dist-message").hidden=!!available;
    $("dist-body").hidden=!available;
    $("dist-retry").hidden=!!table||loading;
    $("dist-save").disabled=!table;
    if(!available){
      $("dist-message").textContent=loading ? "Loading measured reference scores…" : table ?
        "No matched reference comparison for this value." : "Measured reference scores could not be verified. The predictions are still available.";
      return;
    }
    const unit=["ccle","procan"].includes(cohort.id)?"cell lines":
      ["nci60","hipsci-ipsc","kopajtich-fibroblast"].includes(cohort.id)?"donors":"patients";
    $("dist-title").textContent=name+" · Measured in "+cohort.name+" (n = "+
        stats.n.toLocaleString("en-US")+" "+unit+")";
    draw(stats,z,name);
    const title=document.createElement("strong");
    title.textContent=who+" · z = "+fmt(z);
    $("dist-summary").replaceChildren(title,", "+position(z,stats.q).detail+" of measured "+name+" scores.");
  }

  function download(){
    if(!data || !table)return;
    const output=[["reference","gene_id","symbol","n_measured","p10_z","p25_z","median_z","p75_z","p90_z",
      ...data.samples.map(name=>"predicted_z_"+name)]];
    for(const row of data.results){
      const ref=table.get(row.id);
      output.push([data.reference,row.id,row.symbol,ref?.n??"NA",...(ref?.q||Array(5).fill("NA")),
        ...row.values.map(v=>Number.isFinite(v)?v:"NA")]);
    }
    const lines=output.map(row=>row.join("\t")).join("\n")+"\n";
    const href=URL.createObjectURL(new Blob([lines],{type:"text/tab-separated-values;charset=utf-8"}));
    const a=document.createElement("a");
    a.href=href;a.download="bulkbridge-"+data.reference+"-reference-scores.tsv";a.click();
    setTimeout(()=>URL.revokeObjectURL(href),20000);
  }
  $("dist-save").onclick=download;
  $("dist-retry").onclick=load;
  return {mount,clear,switchView,singlePage,heatPage,pickSingle,pickHeat};
})();
