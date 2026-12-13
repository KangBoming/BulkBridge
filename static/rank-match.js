"use strict";
// Worker runs entirely on the device. It has no network calls and returns only
// similarities, coverage and cohort IDs, never expression values or sample IDs.
const geneID = /^(ENSG[0-9]{11})(?:\.[0-9]+)?$/;
const sampleID = /^[A-Za-z0-9_][A-Za-z0-9_. -]{0,79}$/;
const units = {tpm:1e6, "ln1p-tpm":Math.log1p(1e6), "log2p1-tpm":Math.log2(1e6+1),
  counts:Infinity, rpkm:Infinity, fpkm:Infinity};
function invalid(message) { throw new RangeError(message); }
function fields(line, delim) {
  if (!line.includes('"')) return line.split(delim).map(x=>x.trim());
  const row=[];
  let last="", quoted=false;
  for (let i=0;i<line.length;i++) {
    const c=line[i];
    if (c==='"') {
      if (quoted && line[i+1]==='"') { last+='"'; i++; }
      else quoted=!quoted;
    } else if (c===delim && !quoted) {
      row.push(last.trim()); last="";
    } else last+=c;
  }
  if (quoted) invalid("Check quotation marks in the CSV or TSV.");
  row.push(last.trim());
  return row;
}

function parseRNA(text,unit,model) {
  const max=units[unit];
  if (max===undefined) invalid("Choose a supported expression unit.");
  const lines=text.replace(/^\uFEFF/,"").split(/\r\n?|\n/);
  const delim=lines[0].includes("\t")?"\t":",";
  const labels=fields(lines[0],delim).slice(1);
  const across=labels.some(v=>geneID.test(v));
  if (!labels.length || labels.length>(across?80000:32))
    invalid("Check the header. Use Ensembl gene IDs and up to 32 samples.");
  const lookup=new Map(model.genes.map((v,i)=>[v,i]));
  const genes=new Set(), samples=new Set(), data=[];
  function gene(label) {
    const id=geneID.exec(label)?.[1];
    if (!id) invalid("Use human Ensembl gene IDs such as ENSG00000100097.");
    if (genes.has(id)) invalid("Remove duplicate Ensembl IDs, including versioned duplicates.");
    genes.add(id);
    return lookup.get(id);
  }
  function sample(label) {
    if (!sampleID.test(label) || samples.has(label)) invalid("Use short, unique sample IDs. See the input guide.");
    samples.add(label);
    const vector=new Float64Array(lookup.size).fill(NaN);
    data.push(vector);
    return vector;
  }
  const head=labels.map(across?gene:sample);
  let count=0;
  for (let i=1;i<lines.length;i++) {
    if (!lines[i]) continue;
    if (++count>(across?32:80000)) invalid("Use up to 32 samples and 80,000 genes.");
    const row=fields(lines[i],delim);
    if (row.length!==labels.length+1) invalid("Check row lengths and delimiters in the matrix.");
    const id=across?sample(row[0]):gene(row[0]);
    for (let j=0;j<head.length;j++) {
      const field=row[j+1];
      if (!field || /^(na|nan)$/i.test(field)) continue;
      let value=Number(field);
      if (!Number.isFinite(value) || value<0 || value>max+1e-4 || !/^[0-9eE.+-]+$/.test(field))
        invalid("Check the RNA units and numeric range. Use nonnegative expression values or NA.");
      const index=across?head[j]:id;
      if (index===undefined) continue;
      if (unit==="counts") {
        if (!(model.kb[index]>0)) continue;
        value/=model.kb[index];
        if (!Number.isFinite(value)) invalid("Check the range of the counts.");
      }
      (across?id:head[j])[index]=value;
    }
  }
  if (!count) invalid("Add expression measurements to the file.");
  return data;
}

function percentiles(values) {
  const order=[];
  for (let i=0;i<values.length;i++) if (Number.isFinite(values[i])) order.push(i);
  if (order.length<10000) invalid("Each sample needs at least 10,000 measured reference genes. Check the IDs and missing values.");
  order.sort((a,b)=>values[a]-values[b]);
  const ranks=new Float64Array(values.length).fill(NaN);
  for (let i=0,j;i<order.length;i=j) {
    j=i+1;
    while (j<order.length && values[order[j]]===values[order[i]]) j++;
    if (j-i===order.length) invalid("Constant expression profiles cannot be matched.");
    const p=(i+j)/(2*order.length);
    for (let k=i;k<j;k++) ranks[order[k]]=p;
  }
  return ranks;
}

function rankProfiles(text,unit,model,ids) {
  const n=model.genes.length;
  if (model.version!==1 || n!==19973 || model.kb.length!==n || ids.length<2 ||
      ids.some(id=>model.means[id]?.length!==n)) throw Error("Model mismatch");
  const data=parseRNA(text,unit,model);
  const common=[], center=new Float64Array(n);
  for (let j=0;j<n;j++) {
    let sum=0;
    for (const id of ids) {
      const v=model.means[id][j];
      if (v<0) {sum=-1; break;}
      sum+=v;
    }
    if (sum<0) continue;
    common.push(j);
    center[j]=sum/(10000*ids.length);
  }
  return data.map(values=>{
    const ranks=percentiles(values);
    const use=common.filter(j=>Number.isFinite(ranks[j]));
    if (use.length<8000) invalid("Too few genes are shared with the available cohorts for a reliable match.");
    const scores=ids.map(id=>{
      const ref=model.means[id];
      let xy=0,xx=0,yy=0,ab=0,aa=0,bb=0;
      for (const j of use) {
        const r=ref[j]/10000, q=ranks[j], u=center[j];
        const x=q-u, y=r-u, a=q-.5, b=r-.5;
        xy+=x*y; xx+=x*x; yy+=y*y;
        ab+=a*b; aa+=a*a; bb+=b*b;
      }
      const score=xy/Math.sqrt(xx*yy), raw=ab/Math.sqrt(aa*bb);
      if (!Number.isFinite(score+raw)) invalid("The profile lacks enough variation for matching.");
      return {id,score,raw};
    }).sort((a,b)=>b.score-a.score);
    return {shared:use.length,scores};
  });
}
self.onmessage=async ({data})=>{
  try {
    const text=new TextDecoder("utf-8",{fatal:true}).decode(await data.file.arrayBuffer());
    self.postMessage({rows:rankProfiles(text,data.unit,data.model,data.ids)});
  } catch (err) {
    self.postMessage({error:err instanceof RangeError?err.message:
      "Unable to match this matrix. Check the file encoding or choose a reference manually."});
  }
};
