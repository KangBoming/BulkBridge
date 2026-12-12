"use strict";

// Only the public encryption key is distributed with the website.
const publicKey = 'MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAq5JthWL5j6q4dntc41eEcXhXRrrjAx+FfG8qJQpGeS1rSYYlrqszHYWyZnrvg3oRCahYMaFgxdpO2umlLQbYLmiOi3EIhI0W6qB7tZgBI7yj2RIxbnK2lK9C3r44u7ca1dZ46hQAjBfwcj4aE1Kfer/VK/Q1lZQ2IIY1I3MMbRNFC0h2J52WjV4widDLJu3r/Ra/Rnf3NavMXQ+i8BH3b6LPD8M9JtNwSdo8m8gtwB1MqlncxB0+ZBubkjugJNwvk8WD38vBE1XVuzBSWQ7HEs8FmUkJCEjpVLxpsUl2qZdLt/z+bIH+3icXBonGfsRHKsF5HfXZnqdsEX3BVMdqqYKMQp/dGnCzyFJ3pO7sFbspLuaez6YJ8rTG211ZIOlDdvPSHCHyTopHQiZcexLUXGFw1fNXldIhrALN6jzcZC2HsLWwVLi9OXJMRpCvf04PCLDcJqSRYHjvUIA1QzDIsal6zwEBgO6PuSEW5Y69TUYcDKIM8leYDqmKS6n1rOKnAgMBAAE=';
const utf = new TextEncoder();
let service = "";
const noGPU = "Cannot reach the research GPU. Recheck the connection in a moment.";
async function connectGPU() {
  const address = "https://kangboming.github.io/BulkBridge/endpoint.json";
  const response = await fetch(address + "?check=" + Math.floor(Date.now()/30000), {
    cache:"no-store", credentials:"omit", referrerPolicy:"no-referrer",signal:AbortSignal.timeout(12000)
  });
  if (!response.ok) throw Error(noGPU);
  const {url} = await response.json();
  if (!/^https:\/\/[a-z0-9-]+\.gradio\.live$/.test(url)) throw Error(noGPU);
  service = url;
  const answer = await gpuCall("ping");
  return (await answer.json()).online === true;
}

async function gpuCall(op, id, form) {
  if (!service) throw Error(noGPU);
  const header = {op,ts:Math.round(Date.now()/1000),id};
  let contents = new Uint8Array();
  if (form) {
    const multipart = new Response(form);
    header.type = multipart.headers.get("Content-Type");
    contents = new Uint8Array(await multipart.arrayBuffer());
    if (typeof CompressionStream === "function" && contents.length > 65536) {
      const stream = new Blob([contents]).stream().pipeThrough(new CompressionStream("gzip"));
      const packed = new Uint8Array(await new Response(stream).arrayBuffer());
      if (packed.length < contents.length) {
        header.gzip = true;
        contents = packed;
      }
    }
  }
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
    signal:AbortSignal.timeout(op==="submit"?240000:op==="get"?120000:18000)
  };
  const response = await fetch(service+"/v1",options);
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

async function routeRequest(url, options) {
  if (url === "./api/config") {
    const config = await (await fetch("./catalog.json")).json();
    config.online = await connectGPU().catch(()=>false);
    return Response.json(config);
  }
  if (url === "./api/jobs") return gpuCall("submit",undefined,options.body);
  if (url.startsWith("./api/jobs/")) {
    const id = url.split("/").pop();
    if (options.method==="DELETE") return gpuCall("delete",id);
    try {
      return await gpuCall("get",id);
    } catch {
      if (!await connectGPU()) throw Error(noGPU);
      return gpuCall("get",id);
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
