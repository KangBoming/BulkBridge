"use strict";

// Only the public encryption key is distributed with the website.
const publicKey = 'MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAq5JthWL5j6q4dntc41eEcXhXRrrjAx+FfG8qJQpGeS1rSYYlrqszHYWyZnrvg3oRCahYMaFgxdpO2umlLQbYLmiOi3EIhI0W6qB7tZgBI7yj2RIxbnK2lK9C3r44u7ca1dZ46hQAjBfwcj4aE1Kfer/VK/Q1lZQ2IIY1I3MMbRNFC0h2J52WjV4widDLJu3r/Ra/Rnf3NavMXQ+i8BH3b6LPD8M9JtNwSdo8m8gtwB1MqlncxB0+ZBubkjugJNwvk8WD38vBE1XVuzBSWQ7HEs8FmUkJCEjpVLxpsUl2qZdLt/z+bIH+3icXBonGfsRHKsF5HfXZnqdsEX3BVMdqqYKMQp/dGnCzyFJ3pO7sFbspLuaez6YJ8rTG211ZIOlDdvPSHCHyTopHQiZcexLUXGFw1fNXldIhrALN6jzcZC2HsLWwVLi9OXJMRpCvf04PCLDcJqSRYHjvUIA1QzDIsal6zwEBgO6PuSEW5Y69TUYcDKIM8leYDqmKS6n1rOKnAgMBAAE=';
const utf = new TextEncoder();
const noGPU = "Cannot reach the research GPU. Recheck the connection in a moment.";
const endpoints = new Map();
const connecting = new Map();
const directoryRoot = "https://kangboming.github.io/BulkBridge/";
const originalReferences = new Set(["procan", "ccle", "fudan-icca"]);
const referenceServices = new Map();

function referenceService(cohort) {
  if (originalReferences.has(cohort)) return "endpoint";
  return referenceServices.get(cohort) || "clinical";
}

// Public reference files never carry job IDs, uploaded data or sample names.
function directoryFile(path) {
  return fetch(directoryRoot + path, {
    credentials: "omit", referrerPolicy: "no-referrer", redirect: "error",
    signal: AbortSignal.timeout(10000)
  });
}

window.BBPublic = {
  guideIndex() {
    return directoryFile("guide/index.json?v=" + Math.floor(Date.now()/300000));
  },
  guideRanks(digest) {
    if (!/^[a-f0-9]{64}$/.test(digest)) throw Error("Invalid rank index.");
    return directoryFile("guide/ranks.json?sha=" + digest);
  },
  distributionIndex(bucket) {
    return directoryFile("reference/index.json?v=" + bucket);
  },
  distributionTable(key, digest) {
    if (!/^[a-z0-9-]{1,64}$/.test(key) || !/^[a-f0-9]{64}$/.test(digest)) throw Error("Bad reference");
    return directoryFile("reference/" + key + ".tsv?sha=" + digest);
  },
  validationIndex(bucket) {
    return directoryFile("validation/index.json?v=" + bucket);
  },
  validationTable(cohort, digest) {
    if (!/^[a-z0-9][a-z0-9_-]*$/.test(cohort) || !/^[a-f0-9]{64}$/.test(digest))
      throw Error("Invalid validation file.");
    return directoryFile("validation/" + cohort + ".tsv?sha=" + digest);
  }
};

async function parseDirectory(response) {
  const invalid = "The reference directory is unavailable.";
  if (!response.ok) throw Error(invalid);
  const catalog = await response.json();
  if (!Array.isArray(catalog.references) ||
      !["max_samples","max_targets","max_mb","min_genes"].every(key => Number.isInteger(catalog[key]) && catalog[key] > 0))
    throw Error(invalid);
  const services = new Map();
  for (const ref of catalog.references) {
    if (!/^[a-z0-9][a-z0-9_-]*$/.test(ref.id) || services.has(ref.id) ||
        !ref.name || !(ref.samples > 0) || !(ref.rank > 0) || !Array.isArray(ref.targets) || !ref.targets.length)
      throw Error(invalid);
    if (catalog.targetIndex)
      ref.targets = ref.targets.map(t => Number.isInteger(t) ? catalog.targetIndex[t] : t);
    if (!ref.targets.every(t => /^ENSG\d{11}$/.test(t?.id) && typeof t.symbol === "string"))
      throw Error(invalid);
    services.set(ref.id, ref.service === "extension" ? "extension" : "clinical");
  }
  if (![...originalReferences].every(id => services.has(id))) throw Error(invalid);
  delete catalog.targetIndex;
  referenceServices.clear();
  for (const [id, service] of services) referenceServices.set(id, service);
  return catalog;
}

async function readDirectory() {
  try {
    return await parseDirectory(await directoryFile("catalog.json?v=" + Math.floor(Date.now()/300000)));
  } catch {
    return parseDirectory(await fetch("./catalog.json", {mode:"same-origin", redirect:"error"}));
  }
}

async function discover(service) {
  const address = directoryRoot + service + ".json";
  const response = await fetch(address + "?check=" + Math.floor(Date.now()/30000), {
    cache:"no-store", credentials:"omit", referrerPolicy:"no-referrer",signal:AbortSignal.timeout(12000)
  });
  if (!response.ok) throw Error(noGPU);
  const {url} = await response.json();
  if (!/^https:\/\/[a-z0-9-]+\.gradio\.live$/.test(url)) throw Error(noGPU);
  endpoints.set(service, url);
  return url;
}

function endpointFor(service, refresh = false) {
  if (connecting.has(service)) return connecting.get(service);
  if (refresh) endpoints.delete(service);
  if (endpoints.has(service)) return endpoints.get(service);
  const pending = discover(service).finally(() => connecting.delete(service));
  connecting.set(service, pending);
  return pending;
}

async function checkGPU(cohort, refresh = false) {
  const service = referenceService(cohort);
  for (let attempt=0;attempt<2;attempt++) {
    try {
      const url = await endpointFor(service, refresh || attempt>0);
      const answer = await gpuCall(url, "ping");
      return answer.ok && (await answer.json()).online === true;
    } catch {
      if (attempt) return false;
    }
  }
}

async function gpuCall(url, op, id, form, fields = {}, chunk = new Uint8Array()) {
  const header = {...fields,op,ts:Math.round(Date.now()/1000),id};
  const contents = chunk;
  header.compressedReply = typeof DecompressionStream === "function";
  const rsa = await crypto.subtle.importKey("spki",Uint8Array.from(atob(publicKey),c=>c.charCodeAt(0)),
    {name:"RSA-OAEP",hash:"SHA-256"},false,["encrypt"]);
  const rawKey = crypto.getRandomValues(new Uint8Array(32));
  const session = await crypto.subtle.importKey("raw",rawKey,{name:"AES-GCM"},false,["encrypt","decrypt"]);
  const wrapped = await crypto.subtle.encrypt({name:"RSA-OAEP",label:utf.encode("BulkBridge/1")},rsa,rawKey);
  const iv = crypto.getRandomValues(new Uint8Array(12));
  const body = await new Blob([JSON.stringify(header),"\n",contents]).arrayBuffer();
  const encrypted = await crypto.subtle.encrypt({name:"AES-GCM",iv,additionalData:utf.encode("request-v1")},session,body);
  const options = {
    method:"POST",body:new Blob([wrapped,iv,encrypted],{type:"application/octet-stream"}),
    credentials:"omit",referrerPolicy:"no-referrer",cache:"no-store",redirect:"error",
    signal:AbortSignal.timeout(op==="commit" || op==="get" ? 120000 : op==="part" ? 75000 : 35000)
  };
  const response = await fetch(url+"/v1",options);
  if (!response.ok) throw Error(response.status===429?"The server is busy. Retry in one minute.":noGPU);
  const buffer = new Uint8Array(await response.arrayBuffer());
  const result = await crypto.subtle.decrypt({name:"AES-GCM",iv:buffer.slice(0,12),
    additionalData:utf.encode("response-v1")},session,buffer.slice(12));
  const bytes = new Uint8Array(result);
  const text = bytes[0]===31 && bytes[1]===139 ?
    await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).text() :
    new TextDecoder().decode(result);
  const {status,data} = JSON.parse(text);
  if (status===204) return new Response(null,{status});
  return Response.json(data,{status});
}

// Keep all progress and upload identifiers in this tab. Re-encrypt each
// attempt independently. Only a complete, digest-checked body can be submitted.
async function prepareUpload(form) {
  const service = referenceService(form.get("reference"));
  const multipart = new Response(form);
  const type = multipart.headers.get("Content-Type");
  let bytes = new Uint8Array(await multipart.arrayBuffer()), gzip = false;
  if (typeof CompressionStream === "function" && bytes.length > 65536) {
    const stream = new Blob([bytes]).stream().pipeThrough(new CompressionStream("gzip"));
    const compressed = new Uint8Array(await new Response(stream).arrayBuffer());
    if (compressed.length < bytes.length) {
      bytes = compressed;
      gzip = true;
    }
  }
  const hex = raw => Array.from(raw,v=>v.toString(16).padStart(2,"0")).join("");
  const id = hex(crypto.getRandomValues(new Uint8Array(32)));
  const digest = hex(new Uint8Array(await crypto.subtle.digest("SHA-256",bytes)));
  const size = 128 * 1024;
  const total = Math.ceil(bytes.length / size);
  const accepted = new Set();
  let confirming = false;
  return async function transfer(progress) {
    const pause = ms=>new Promise(resolve=>setTimeout(resolve,ms));
    const partNote = () => progress(accepted.size,total,confirming);
    let stopped = false;
    async function send(op,fields,chunk) {
      for (let attempt=0;attempt<4;attempt++) {
        if (stopped) return;
        if (attempt) {
          progress(accepted.size,total,confirming,attempt);
          await pause(800 * 2**(attempt-1));
        }
        if (stopped) return;
        try {
          const endpoint = await endpointFor("upload",attempt>0);
          const response = await gpuCall(endpoint,op,id,null,{total,digest,...fields},chunk);
          if (response.ok) return response;
          const data = await response.clone().json();
          if (data.code==="pending" || (op==="part" && data.code==="busy")) continue;
          if (op==="commit") return response;
          const error = new Error(data.detail || "A file part could not be validated. Check your matrix.");
          error.status=response.status;
          throw error;
        } catch (error) {
          if (error.status) throw error;
        }
      }
      const error = new Error(confirming ?
        "The server has not confirmed this submission. Reconnect to the same upload to check its receipt. Do not submit a second job." :
        "The upload paused because the network did not respond. Resume in this tab within 20 minutes. Confirmed parts are retained.");
      error.paused=true;
      throw error;
    }
    partNote();
    if (!confirming) {
      const pending=Array.from({length:total},(_,i)=>i).filter(i=>!accepted.has(i));
      async function lane() {
        try {
          while (!stopped && pending.length) {
            const index=pending.shift();
            const reply=await send("part",{index},bytes.subarray(index*size,(index+1)*size));
            if (!reply) return;
            if ((await reply.json()).index!==index) throw Error("Unconfirmed file part. Please resume the upload.");
            accepted.add(index);
            partNote();
          }
        } catch (e) { stopped=true; throw e; }
      }
      const states=await Promise.allSettled(Array.from({length:Math.min(3,pending.length)},lane));
      const failure=states.find(a=>a.status==="rejected");
      if (failure) throw failure.reason;
      if (accepted.size!==total) throw Error("Upload incomplete. No prediction has been requested.");
      confirming=true;
      bytes=null;
    }
    partNote();
    const response=await send("commit",{service,type,gzip});
    if (response.status===410) {
      return Response.json({detail:"This upload confirmation has expired. Submission could not be verified. Check any saved job link before starting again."},{status:410});
    }
    return response;
  };
}

async function routeRequest(url, options = {}) {
  if (url === "./api/config") return Response.json(await readDirectory());
  if (url === "./api/jobs") {
    const send = options.transfer || await prepareUpload(options.body);
    return send(options.onUpload || (()=>{}));
  }
  if (url.startsWith("./api/jobs/")) {
    const id = url.split("/").pop();
    const service = id.startsWith("bbc0ffee") ? "extension" :
      id.startsWith("c1a55e01") ? "clinical" : "endpoint";
    const endpoint = await endpointFor(service, options.refresh);
    if (options.method==="DELETE") return gpuCall(endpoint, "delete", id);
    try {
      return await gpuCall(endpoint, "get", id);
    } catch (error) {
      const latest = await endpointFor(service, true);
      if (latest === endpoint) throw error;
      return gpuCall(latest, "get", id);
    }
  }
  if (url.startsWith("./api/demo/")) return fetch("./example/"+url.split("/").pop()+".json");
  return fetch(url,{cache:"no-store",...options});
}

let resultUrl;
function releaseResults() {
  if (resultUrl) URL.revokeObjectURL(resultUrl);
  resultUrl = undefined;
}
function prepareDownload(data) {
  releaseResults();
  const lines = ["reference\tsample_id\tmatched_genes\tgene_id\tsymbol\tpredicted_protein_z"];
  data.samples.forEach((name,i) => {
    for (const row of data.results) {
      lines.push([data.reference,name,data.matched_genes[i],row.id,row.symbol,row.values[i]].join("\t"));
    }
  });
  resultUrl = URL.createObjectURL(new Blob([lines.join("\n")+"\n"],{type:"text/tab-separated-values;charset=utf-8"}));
  const link = document.getElementById("download-results");
  link.href = resultUrl;
  link.download = "bulkbridge-"+data.reference+".tsv";
}
