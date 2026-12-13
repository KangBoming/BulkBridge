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
  const category=id=>meta[id]?.type+" / "+meta[id]?.disease;

  async function index() {
    if (!indexTask) indexTask=(async()=>{
      const response=await BBPublic.guideIndex();
      if (!response.ok) throw Error("Reference details unavailable.");
      const data=await response.json();
      if (data.version!==1 || !data.profiles || !/^[a-f0-9]{64}$/.test(data.sha256)) throw Error("Unknown index");
      meta=data.profiles;
      describe();
      fillTypes();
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
    if (!refs.has(id) || $("inputs").disabled) return;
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
    const items=report?report.ranking.map(row=>refs.get(row.id)):[...refs.values()];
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
      pick.disabled=chosen;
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
    const ranking=ids.map(id=>{
      const values=rows.map(r=>r.scores.find(s=>s.id===id));
      return {id,score:values.reduce((s,v)=>s+v.score,0)/rows.length,
        votes:rows.filter(r=>r.scores[0].id===id).length};
    }).sort((a,b)=>b.score-a.score);
    const best=ranking[0], gap=best.score-ranking[1].score;
    const shared=Math.min(...rows.map(r=>r.shared));
    const weak=rows.some(r=>{
      const row=r.scores.find(x=>x.id===best.id);
      return row.score<.60 || row.raw<.80;
    });
    const different=rows.filter(r=>category(r.scores[0].id)!==category(best.id)).length;
    let note, reason;
    if (shared<12000) {
      note="Limited overlap";
      reason="Too few shared genes for one recommendation. Check gene coverage and sample source.";
    } else if (different>0) {
      note="Samples favor different groups";
      reason="Check individual matches below. Consider separate runs for distinct sample sources.";
    } else if (weak || best.score<.60) {
      note="No clear match";
      reason="One or more profiles have low RNA similarity. Check the input units and tissue before choosing.";
    } else if (gap<.06 || best.votes<=rows.length/2) {
      note="Similar references";
      reason=category(best.id)===category(ranking[1].id)?
        "These cohorts cover similar samples. Compare panel size, protein coverage and validation.":
        "Use the known sample source and disease to decide between these close matches.";
    }
    if (note==="Similar references" && ["ccle","procan"].every(id=>ranking.slice(0,2).some(r=>r.id===id)))
      reason="Both match cancer cell lines. ProCan includes more cell lines. CCLE covers more proteins.";
    return {ranking,rows,note,reason,shared};
  }
  function drawReport() {
    const box=$("match-result");
    const {ranking,rows,note,reason,shared}=report;
    const best=ranking[0], chosen=selectedId()===best.id;
    const ref=refs.get(best.id), p=meta[best.id];
    box.replaceChildren();
    const heading=el("div",note||"Suggested · "+ref.name,"match-lead");
    if (note) heading.classList.add("match-caution");
    box.append(heading);
    if (note) box.append(el("p",reason,"hint"));
    else {
      box.append(el("p",p.disease+" · "+cardInfo(ref),"hint"));
      const use=button(chosen?"Selected":"Use this cohort",()=>select(best.id),"guide-button");
      use.id="match-use";
      use.disabled=chosen;
      box.append(use);
    }
    const list=el("ol",null,"shortlist");
    list.setAttribute("aria-label","Top cohorts by mean RNA similarity");
    for (const row of ranking.slice(0,3)) {
      const item=el("li");
      item.append(el("span",refs.get(row.id).name),el("strong",row.score.toFixed(3)));
      if (row.id===selectedId()) item.className="match-current";
      list.append(item);
    }
    box.append(list);
    const coverage=rows.length===1?fmt(shared)+" shared genes":
      rows.length+" samples · ≥"+fmt(shared)+" shared genes per sample";
    box.append(el("p","RNA similarity · "+coverage,"hint"));
    if (rows.length>1) {
      const more=el("details");
      more.append(el("summary","Closest cohort by sample"));
      rows.forEach(({scores},i)=>{
        const best=scores[0];
        const flag=best.score<.60||best.raw<.80?" · weak":best.score-scores[1].score<.06?" · close":"";
        more.append(el("p","Sample "+(i+1)+" · "+refs.get(best.id).name+" ("+best.score.toFixed(3)+")"+flag,"hint"));
      });
      box.append(more);
    }
    box.append(el("p","Confirm the source before use. Similarity does not measure prediction accuracy.","hint"));
    box.append(button("Compare all cohorts",open));
  }
  async function match(file,unit,synthetic) {
    const token=++version;
    clearWorker();
    report=null;
    if ($("ref-guide").open) showCards();
    if (!file) return message("Choose a matrix and confirm its units to compare expression patterns in your browser. You decide which cohort to use.");
    if (synthetic) return message("The example is synthetic and has no biological source. Choose a cohort manually to try a prediction.");
    message("Comparing expression patterns in your browser…");
    const failed=()=>{
      if (version!==token) return;
      clearWorker();
      message("RNA matching is unavailable. Use Compare cohorts to choose by sample source.");
      $("match-result").append(button("Retry matching",()=>match(file,unit,false)));
    };
    try {
      const model=await ranks();
      if (token!==version) return;
      const ids=[...refs.keys()];
      if (!ids.every(id=>meta[id] && model.means?.[id])) return failed();
      worker=new Worker(new URL("./static/rank-match.js?v=guide-1",document.baseURI));
      worker.onerror=failed;
      worker.onmessageerror=failed;
      worker.onmessage=({data})=>{
        if (token!==version) return;
        clearWorker();
        if (data.error) return message(data.error);
        report=summarize(data.rows,ids);
        drawReport();
        if ($("ref-guide").open) showCards();
      };
      watchdog=setTimeout(failed,30000);
      worker.postMessage({file,unit,ids,model});
    } catch { failed(); }
  }
  window.BBGuide={
    reminder(id) {
      if (!report) return "";
      if (report.note) return report.note+". Verify the sample source before you run.";
      const top=report.ranking[0].id;
      return top===id?"":"RNA matching suggested "+refs.get(top).name+". Check your selection before you run.";
    },
    init(catalog,getSelection) {
      for (const r of catalog) refs.set(r.id,r);
      getTargets=getSelection;
      fillTypes();
      $("ref-search").oninput=showCards;
      $("ref-type").onchange=showCards;
      $("ref-reset").onclick=resetFilters;
      $("ref-browse").onclick=open;
      $("match-method").onclick=()=>$("match-help").showModal();
      match(null);
      index().catch(()=>{});
    },
    refresh() { describe(); if (report) drawReport(); },
    match,open
  };
})();
