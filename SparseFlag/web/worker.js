/* SparseFlag Web V1.0.1. Only application assets are allowed through this worker. */
'use strict';
let invoke;
let currentId;
function emit(kind, details = {}) {
  self.postMessage({kind, id: currentId, ...details});
}
function runtimeFiles(bundle, base) {
  const names = ['vendor/pyodide.js','vendor/pyodide.asm.js','vendor/pyodide.asm.wasm',
    'vendor/python_stdlib.zip','vendor/pyodide-lock.json','sparseflag.zip','bridge.py'];
  const urls = new Map(names.map(name => [new URL(name, base).href,name]));
  const request = self.fetch.bind(self);
  // A packaged HTML file carries the same assets in memory. The site only
  // reads literal relative filenames. Graph data never participates in a URL.
  self.fetch = async (resource, options) => {
    const url = typeof resource === 'string' ? resource : resource.url || String(resource);
    const key = urls.get(url);
    if (!key) throw new Error('Unexpected dependency');
    if (bundle) {
      return new Response(bundle[key], {headers:{'Content-Type':key.endsWith('.wasm') ? 'application/wasm':'application/octet-stream'}});
    }
    const versioned=(key==='bridge.py'||key==='sparseflag.zip')?url+'?v=1.0.1':url;
    const res = await request(versioned, {...options, credentials:'omit', referrerPolicy:'no-referrer'});
    if (!res.ok) throw new Error(key+' HTTP '+res.status);
    return res;
  };
  return path => new URL(path,base).href;
}
async function start({bundle,root}) {
  const begin = performance.now();
  const base = bundle ? 'https://offline.invalid/solver/' : root;
  const file = runtimeFiles(bundle,base);
  const load = async name => {
    const url = bundle ? URL.createObjectURL(new Blob([bundle[name]],{type:'text/javascript'})) : file(name);
    try {return await import(url)} finally {if(bundle) URL.revokeObjectURL(url)}
  };
  const [loader,asm,core,source,lock] = await Promise.all([
    load('vendor/pyodide.js'),load('vendor/pyodide.asm.js'),
    fetch(file('sparseflag.zip')).then(r=>r.arrayBuffer()),
    fetch(file('bridge.py')).then(r=>r.text()),
    fetch(file('vendor/pyodide-lock.json')).then(r=>r.text())
  ]);
  emit('stage',{step:'python'});
  const py = await loader.loadPyodide({
    indexURL:file('vendor/'), createPyodideModule:asm.default,
    lockFileContents:lock, stdLibURL:file('vendor/python_stdlib.zip'),
    fullStdLib:false, packages:[], stdout:()=>{}, stderr:()=>{}
  });
  emit('stage',{step:'engine'});
  py.FS.writeFile('/tmp/core.zip',new Uint8Array(core));
  py.runPython("import sys, zipfile, os\nwith zipfile.ZipFile('/tmp/core.zip') as z: z.extractall('/solver')\nos.remove('/tmp/core.zip')\nsys.path.insert(0,'/solver')\nsys.dont_write_bytecode=True");
  py.runPython(source);
  invoke=py.globals.get('execute');
  emit('ready',{initMs:performance.now()-begin,python:py.runPython("sys.version.split()[0]")});
}
self.onmessage = async ({data})=>{
  currentId=data.id;
  try {
    if(data.op==='init') {await start(data);return}
    const t0=performance.now();
    const raw=invoke(data.op, data.input, progress=>emit('progress',{value:JSON.parse(progress)}));
    const value=JSON.parse(raw);
    emit('result',{value,computeMs:performance.now()-t0});
  }catch(e){
    emit('failure',{details:String(e.stack||e).slice(-2700)});
  }
};
