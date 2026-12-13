"use strict";
(() => {
  const $=id=>document.getElementById(id);
  const fmt=n=>n.toLocaleString("en-US");
  const sourceTypes={cell:"Cancer cell lines",tumor:"Tumor tissue",blood:"Blood or marrow",
    adjacent:"Tumor-adjacent tissue",culture:"Other cultured cells"};
  const el=(tag,text,cl="")=>{
    const item=document.createElement(tag);
    if (text!=null) item.textContent=text;
    if (cl) item.className=cl;
    return item;
  };
  function button(text,action,cl="text") {
    const b=el("button",text,cl);
    b.type="button";
    b.onclick=action;
    return b;
  }
  const refs=new Map();
  let getTargets=()=>[], meta={}, indexTask, modelTask, version=0, worker, watchdog, report;
  const validation=new Map();
  const selectedId=()=>$("reference").value;
  const cardInfo=ref=>fmt(ref.samples)+" profiles · "+fmt(ref.targets.length)+" proteins";
  let fileState=null, unitState, synthetic=false, cachedRows, currentIds=[], ready=false;
  const source=()=>$("sample-source").value, disease=()=>$("sample-disease").value;
  const label=t=>t==="Intrahepatic cholangiocarcinoma"?t+" (iCCA)":t;
  function placeholder(text) {
    const opt=new Option(text,"",true,true);
    opt.disabled=true;
    return opt;
  }
  function eligible() {
    if (!source() || !disease() || !fileState) return [];
    if (disease()==="other" && (!$("sample-ack").checked || $("sample-other").value.trim().length<2)) return [];
    return [...refs.keys()].filter(id=>{
      const p=meta[id];
      return p?.type===source() && (source()==="cell" || disease()==="other" || p.disease===disease());
    });
  }
  function allowed(id) {
    return ready && !!id && currentIds.includes(id) && eligible().includes(id);
  }
  function setDisease() {
    const choose=$("sample-disease"), type=source();
    const cell=type==="cell", culture=type==="culture";
    $("disease-label").textContent=cell?"Cancer lineage":culture?"Cell type":"Cancer type";
    choose.replaceChildren(placeholder(!type?"Choose a source first":cell?"Choose a lineage":culture?"Choose a cell type":"Choose a cancer"));
    choose.disabled=!type;
    const terms=new Set();
    for (const id of refs.keys()) {
      const p=meta[id];
      if (p && (cell?["tumor","blood"].includes(p.type):p.type===type)) terms.add(p.disease);
    }
    if (cell) choose.add(new Option("Multiple cancer lineages","mixed"));
    for (const d of [...terms].sort()) choose.add(new Option(label(d),d));
    if (type) choose.add(new Option(cell?"Other cancer lineage":"Other / not listed","other"));
    $("source-hint").textContent=cell?"Cell line panels cover multiple cancer lineages. RNA similarity helps compare those panels.":
      type==="adjacent"?"Select the cancer associated with the adjacent tissue. Healthy donor tissue is a different sample source.":
      "Use the known sample origin. For multiple tumor types, submit separate files.";
    diseaseChange();
  }
  function diseaseChange() {
    const custom=disease()==="other", warn=custom && source()!=="cell";
    $("sample-disease").title=$("sample-disease").selectedOptions[0]?.text||"";
    $("other-details").hidden=!custom;
    $("sample-other").value="";
    $("sample-other").disabled=!custom;
    $("sample-other").required=custom;
    $("sample-ack").checked=false;
    $("sample-ack").disabled=!warn;
    $("sample-ack").required=warn;
    $("sample-ack").closest("label").hidden=!warn;
    $("other-details").querySelector("p").hidden=!warn;
    startMatch();
  }
  function updateChoices(ids, prompt) {
    ready=Boolean(ids.length);
    currentIds=ids;
    const select=$("reference");
    select.replaceChildren(placeholder(prompt));
    for (const id of ids) select.add(new Option(refs.get(id).name,id));
    select.disabled=!ready;
    select.dispatchEvent(new Event("change",{bubbles:true}));
  }
  function populate() {
    const field=$("sample-source");
    const types=new Set([...refs.keys()].map(id=>meta[id]?.type));
    field.replaceChildren(placeholder("Choose a source"));
    for (const t of ["tumor","cell","blood","adjacent","culture"])
      if (types.has(t)) field.add(new Option(sourceTypes[t],t));
    field.disabled=false;
    setDisease();
  }

  async function index() {
    if (!indexTask) indexTask=(async()=>{
      const response=await BBPublic.guideIndex();
      if (!response.ok) throw Error("Reference details unavailable.");
      const data=await response.json();
      if (data.version!==1 || !data.profiles || !/^[a-f0-9]{64}$/.test(data.sha256)) throw Error("Unknown index");
      const first=!Object.keys(meta).length;
      meta=data.profiles;
      describe();
      fillTypes();
      if (first) populate();
      if ($("ref-guide").open) showCards();
      return data;
    })().catch(e=>{indexTask=undefined;throw e;});
    return indexTask;
  }
  async function ranks() {
    const info=await index();
    if (!modelTask) modelTask=(async()=>{
      const response=await BBPublic.guideRanks(info.sha256);
      if (!response.ok) throw Error("Reference summaries not available.");
      const raw=await response.arrayBuffer();
      const hash=new Uint8Array(await crypto.subtle.digest("SHA-256",raw));
      if (Array.from(hash,x=>x.toString(16).padStart(2,"0")).join("")!==info.sha256) throw Error("Dataset mismatch");
      return JSON.parse(new TextDecoder().decode(raw));
    })().catch(e=>{modelTask=indexTask=undefined;throw e;});
    return modelTask;
  }
  function describe() {
    const entry=meta[selectedId()];
    $("ref-description").textContent=entry?.description||"";
  }
  function select(id) {
    if (!allowed(id) || !refs.has(id) || $("inputs").disabled) return;
    if ($("ref-guide").open) $("ref-guide").close();
    if (id!==selectedId()) {
      $("reference").value=id;
      $("reference").dispatchEvent(new Event("change",{bubbles:true}));
    }
    $("reference").focus();
  }
  function fillTypes() {
    const select=$("ref-type"), chosen=select.value;
    const available=new Set(Array.from(refs.keys(),id=>meta[id]?.type));
    select.replaceChildren(new Option("All sources",""));
    for (const [key,label] of Object.entries(sourceTypes))
      if (available.has(key)) select.add(new Option(label,key));
    if (available.has(chosen)) select.value=chosen;
  }
  function status(id) {
    const s=validation.get(id);
    return s==="complete"?"Tenfold OOF complete":s==="running"?"Tenfold OOF in progress":
      s==="queued"?"Tenfold OOF pending":s==="unavailable"?"Validation unconfirmed":"Checking validation…";
  }
  function checkStatus() {
    for (const id of refs.keys()) {
      BBData.validationStatus(id).then(v=>v?.status||"unavailable").catch(()=>"unavailable").then(s=>{
        validation.set(id,s);
        const badge=$("ref-oof-"+id);
        if (badge) {
          badge.textContent=status(id);
          badge.dataset.state=s;
        }
      });
    }
  }
  function showCards() {
    const text=$("ref-search").value.trim().toLowerCase(), type=$("ref-type").value;
    const targets=$("all").checked?[]:getTargets(), list=$("ref-list");
    list.replaceChildren();
    const items=report?report.ranking.map(row=>refs.get(row.id)):ready?currentIds.map(id=>refs.get(id)):[...refs.values()];
    $("guide-info").textContent=ready?"Showing cohorts compatible with your sample details.":"Preview only. Add an RNA matrix and complete both sample fields to select a cohort.";
    let total=0;
    for (const ref of items) {
      const id=ref.id, p=meta[id]||{}, chosen=id===selectedId();
      if (type && p.type!==type) continue;
      const title=sourceTypes[p.type]||BBData.group(id);
      const haystack=[id,ref.name,p.description,title,p.disease,p.assay].join(" ").toLowerCase();
      if (text && !text.split(/\s+/).every(t=>haystack.includes(t))) continue;
      total++;
      const card=el("article",null,"ref-card");
      const head=el("div",null,"ref-meta");
      const badge=el("span",status(id),"ref-oof");
      badge.id="ref-oof-"+id;
      badge.dataset.state=validation.get(id)||"";
      head.append(el("span",title),badge);
      const tie=report?.ranking.find(r=>r.id===id);
      const heading=el("h3",ref.name);
      const stats=el("div",cardInfo(ref)+(p.assay?" · "+p.assay:""),"ref-stats");
      card.append(head,heading,stats);
      if (p.description) card.append(el("p",p.description));
      if (tie || targets.length) {
        const detail=[];
        if (tie) detail.push("RNA similarity "+tie.score.toFixed(3));
        if (targets.length) {
          const n=targets.filter(g=>ref.targets.some(p=>p.id===g)).length;
          detail.push(n+"/"+targets.length+" selected proteins covered");
        }
        card.append(el("p",detail.join(" · "),"ref-coverage"));
      }
      const actions=el("div",null,"ref-actions");
      if (p.source && p.source.startsWith("https://")) {
        const link=el("a","Source ↗","text");
        link.href=p.source;
        link.target="_blank";
        link.rel="noopener noreferrer";
        actions.append(link);
      }
      const pick=button(chosen?"Selected":"Select cohort",()=>select(id),"guide-button");
      pick.setAttribute("aria-label",(chosen?"Selected ":"Select ")+ref.name);
      pick.dataset.refId=id;
      pick.disabled=chosen || !allowed(id);
      if (!ready) pick.hidden=true;
      actions.append(pick);
      card.append(actions);
      if (chosen) card.dataset.active="true";
      list.append(card);
    }
    $("ref-count").textContent=total+" of "+refs.size+" cohorts"+(report?" · Sorted by RNA similarity":"");
    if (!total) list.append(el("p","No matching cohort. Try another search or reset the filters. A suitable tissue may be absent.","hint"));
    list.scrollTop=0;
  }
  function resetFilters() {
    $("ref-search").value="";
    $("ref-type").value="";
    showCards();
  }
  function open() {
    if (!refs.size || $("inputs").disabled) return;
    if (!indexTask) index().catch(()=>{});
    resetFilters();
    checkStatus();
    $("ref-guide").showModal();
  }
  function message(text) { $("match-result").replaceChildren(el("p",text,"hint")); }
  function clearWorker() {
    clearTimeout(watchdog);
    worker?.terminate();
    worker=null;
  }
  function summarize(rows,ids) {
    const filtered=rows.map(r=>({...r,scores:r.scores.filter(v=>ids.includes(v.id))}));
    rows=filtered;
    const ranking=ids.map(id=>{
      const values=rows.map(r=>r.scores.find(s=>s.id===id));
      return {id,score:values.reduce((s,v)=>s+v.score,0)/rows.length,
        votes:rows.filter(r=>r.scores[0].id===id).length};
    }).sort((a,b)=>b.score-a.score);
    const best=ranking[0], gap=ranking.length>1?best.score-ranking[1].score:Infinity;
    const shared=Math.min(...rows.map(r=>r.shared));
    const weak=rows.some(r=>{
      const s=r.scores.find(x=>x.id===best.id);
      return s.score<.60 || s.raw<.80;
    });
    const exploratory=disease()==="other" && source()!=="cell";
    const single=ranking.length===1;
    let note="", reason="";
    if (exploratory) {
      note="No exact disease match";
      reason="Review these same-source references for exploratory use only.";
    } else if (shared<12000 || weak) {
      note=single?"Weak RNA match":"No clear RNA match";
      reason=single?"Only one cohort matches the sample details. Confirm the source and expression units before use.":
        "At least one sample has low similarity. Choose by study design, coverage and validation.";
    } else if (!single && (gap<.06 || best.votes<=rows.length/2)) {
      note="Similar references";
      reason=source()==="cell"?"ProCan covers more cell lines. CCLE covers more proteins.":
        "The leading cohort is uncertain. Compare protein coverage and validation.";
    }
    return {ranking,rows,note,reason,shared,single,exploratory};
  }
  function drawReport() {
    const box=$("match-result");
    const {ranking,rows,note,reason,shared}=report;
    const best=ranking[0], chosen=selectedId()===best.id;
    const ref=refs.get(best.id), p=meta[best.id];
    box.replaceChildren();
    const {single,exploratory}=report;
    const heading=single&&!exploratory?"Source match · "+ref.name:note||"Suggested · "+ref.name;
    box.append(el("div",heading,"match-lead"));
    if (single && !exploratory) {
      box.append(el("p",p.disease+" · "+cardInfo(ref),"hint"));
      box.append(el("p","Mean RNA similarity "+best.score.toFixed(3)+" · "+rows.length+(rows.length===1?" sample":" samples"),"match-metrics"));
    }
    if (note) box.append(el("p",(single&&!exploratory?note+". ":"")+reason,"hint match-caution"));
    if (!exploratory && (single || !note)) {
      const use=button(chosen?"Selected":"Use this cohort",()=>select(best.id),"guide-button");
      use.id="match-use";
      use.disabled=chosen;
      box.append(use);
    }
    if (!single || exploratory) {
      const list=el("ol",null,"shortlist");
      list.setAttribute("aria-label","Matching cohorts by mean RNA similarity");
      for (const row of ranking.slice(0,3)) {
        const item=el("li");
        item.append(el("span",refs.get(row.id).name),el("strong",row.score.toFixed(3)));
        if (row.id===selectedId()) item.className="match-current";
        list.append(item);
      }
      box.append(list);
      box.append(el("p","Mean RNA similarity · "+rows.length+(rows.length===1?" sample":" samples"),"hint"));
    }
    box.append(el("p",(rows.length>1?"≥":"")+fmt(shared)+" shared genes per sample","hint"));
    if (rows.length>1) {
      const more=el("details");
      more.append(el("summary","Closest cohort by sample"));
      rows.forEach(({scores},i)=>{
        const best=scores[0];
        const flag=best.score<.60||best.raw<.80?" · weak":scores.length>1 && best.score-scores[1].score<.06?" · close":"";
        more.append(el("p","Sample "+(i+1)+" · "+refs.get(best.id).name+" ("+best.score.toFixed(3)+")"+flag,"hint"));
      });
      box.append(more);
    }
    box.append(el("p","Confirm the source before use. Similarity does not measure prediction accuracy.","hint"));
    if (!single) box.append(button("Compare matching cohorts",open));
  }
  function match(file,unit,isExample,reset=false) {
    const changed=fileState!==file || unitState!==unit;
    fileState=file;
    unitState=unit;
    synthetic=isExample;
    if (changed) cachedRows=null;
    if (reset || !file) {
      $("sample-source").value="";
      setDisease();
    } else startMatch();
  }
  function metadataError() {
    message("Cohort details could not load. Reconnect to continue.");
    $("match-result").append(button("Reload cohort details",()=>index().catch(metadataError)));
  }
  async function startMatch() {
    const token=++version;
    clearWorker();
    report=null;
    updateChoices([],!fileState?"Add an RNA matrix first":"Complete sample details first");
    if ($("ref-guide").open) showCards();
    if (!fileState) return message("Add your matrix and enter the sample source and cancer or cell type. Matching runs in your browser.");
    if (!Object.keys(meta).length) return index().catch(metadataError);
    const ids=eligible();
    if (!ids.length) return message("Complete the required sample details to see compatible references.");
    if (synthetic) {
      message("Synthetic example. Choose a compatible cohort manually to explore the workflow.");
      return updateChoices(ids,"Choose a cohort");
    }
    const done=rows=>{
      if (token!==version) return;
      cachedRows=rows;
      report=summarize(rows,ids);
      updateChoices(report.ranking.map(r=>r.id),"Choose a matching cohort");
      drawReport();
      if ($("ref-guide").open) showCards();
    };
    if (cachedRows) return done(cachedRows);
    message("Checking your matrix and matching compatible references…");
    const failed=()=>{
      if (version!==token) return;
      clearWorker();
      message("RNA comparison is unavailable. Choose a source-matched cohort manually or retry.");
      updateChoices(ids,"Select by sample details");
      $("match-result").append(button("Retry matching",startMatch));
    };
    try {
      const model=await ranks();
      if (version!==token) return;
      const all=[...refs.keys()];
      if (!all.every(id=>meta[id] && model.means?.[id])) return failed();
      worker=new Worker(new URL("./static/rank-match.js?v=source-2",document.baseURI));
      worker.onerror=worker.onmessageerror=failed;
      worker.onmessage=({data})=>{
        if (version!==token) return;
        clearWorker();
        if (data.error) {
          updateChoices([],"Check the matrix and units");
          return message(data.error);
        }
        done(data.rows);
      };
      watchdog=setTimeout(failed,45000);
      worker.postMessage({file:fileState,unit:unitState,ids:all,model});
    } catch { failed(); }
  }
  window.BBGuide={
    allowed,
    reminder(id) {
      if (!report) return "";
      if (report.note) return report.note+". Verify the sample source before you run.";
      if (report.single) return "This selection matches your sample details.";
      const top=report.ranking[0].id;
      return top===id?"":"RNA matching suggested "+refs.get(top).name+". Check your selection before you run.";
    },
    init(catalog,getSelection) {
      for (const r of catalog) refs.set(r.id,r);
      getTargets=getSelection;
      fillTypes();
      $("sample-source").onchange=setDisease;
      $("sample-disease").onchange=diseaseChange;
      $("sample-other").oninput=()=>{
        $("sample-ack").checked=false;
        startMatch();
      };
      $("sample-ack").onchange=startMatch;
      $("ref-search").oninput=showCards;
      $("ref-type").onchange=showCards;
      $("ref-reset").onclick=resetFilters;
      $("ref-browse").onclick=open;
      $("match-method").onclick=()=>$("match-help").showModal();
      match(null);
      index().catch(metadataError);
    },
    refresh() { describe(); if (report) drawReport(); },
    match,open
  };
})();
