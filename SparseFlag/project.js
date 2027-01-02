'use strict';

const byId = id => document.getElementById(id);
const range = n => Array.from({length:n}, (_, i) => i);
const ring = (n, radius, start = 0) => range(n).map(i => {
  const a = start + 2 * Math.PI * i / n;
  return [radius * Math.cos(a), radius * Math.sin(a)];
});
const cycle = (n, offset = 0) => range(n).map(i => [offset+i, offset+(i+1)%n]);
const prism = n => [...cycle(n), ...cycle(n,n), ...range(n).map(i => [i,n+i])];
const square = [[-108,-44],[40,-44],[40,104],[-108,104]];

// The record IDs and exponents refer to the V1.0.1 atlas. Positions are drawing coordinates.
const examples = [
  {id:597, input:'Q3', en:'Cube Q₃', zh:'立方体 Q₃', lower:'3/2', upper:'8/5',
   vertices:[...square, ...square.map(([x,y]) => [x+68,y-60])], edges:prism(4)},
  {id:36, input:'Prism6', en:'Hexagonal prism', zh:'六棱柱', lower:'3/2', upper:'3/2',
   vertices:[...ring(6,121), ...ring(6,60)], edges:prism(6)},
  {id:35, input:'K3,3', en:'K₃,₃', zh:'K₃,₃', lower:'5/3', upper:'5/3',
   vertices:[[-102,-99],[-102,0],[-102,99],[102,-99],[102,0],[102,99]],
   edges:range(3).flatMap(i => range(3).map(j => [i,3+j]))},
  {id:5, input:'1100/0110/0011/1001', en:'Octagon C₈', zh:'八边形 C₈', lower:'6/5', upper:'5/4',
   vertices:ring(8,111,Math.PI/8), edges:cycle(8)}
];

function diagram(graph, large = false) {
  const {vertices, edges} = graph;
  const point = i => vertices[i].map(x => x.toFixed(2)).join(' ');
  const left = graph.id === 35 ? i => i<3 : i => (i + (graph.id !== 5 && i >= vertices.length/2 ? 1 : 0)) % 2 === 0;
  let svg = '<svg viewBox="'+(large?'-150 -132 300 264':'-139 -139 278 278')+'" aria-hidden="true" fill="none">';
  // A crossing of two edges is not a vertex. Mark vertices with outlined discs.
  for(const [i,j] of edges) {
    const stroke = !large?'currentColor':graph.id===597 && [i,j].includes(7)?'#74a8bb':'#a2dedb';
    svg += '<path d="M'+point(i)+'L'+point(j)+'" stroke="'+stroke+'" stroke-width="'+(large?2.3:9)+'"/>';
  }
  vertices.forEach(([x,y],i) => {
    const color = !large?'currentColor':left(i)?'#80ebc8':'#d6e9ff';
    const xy = ' cx="'+x.toFixed(2)+'" cy="'+y.toFixed(2)+'"';
    if(large) svg += '<circle'+xy+' r="14.5" fill="'+color+'" fill-opacity=".10"/>';
    svg += '<circle'+xy+' r="'+(large?8.4:16)+'" fill="'+color+'" stroke="'+(large?'#123343':'none')+'" stroke-width="2.4"/>';
  });
  return svg+'</svg>';
}

const choices = byId('choices');
let current = 0;
examples.forEach((graph,i) => {
  const button = document.createElement('button');
  button.type='button';
  button.innerHTML=diagram(graph);
  button.addEventListener('click', () => {current=i; showExample()});
  choices.append(button);
});
function showExample(){
  const lang = sfLocale.value;
  const graph = examples[current], exact = graph.lower===graph.upper;
  byId('try-online').href = 'web/?lang='+lang+'#graph='+encodeURIComponent(graph.input);
  byId('example').href = 'atlas/?record='+graph.id+'&lang='+lang;
  byId('drawing').innerHTML=diagram(graph,true);
  byId('name').textContent=graph[lang];
  byId('equation').innerHTML=exact?'<i>α</i> = '+graph.upper:graph.lower+' ≤ <i>α</i> ≤ '+graph.upper;
  byId('equation').classList.toggle('equal',exact);
  Array.from(choices.children).forEach((btn,i)=>{
    btn.title = examples[i][lang];
    btn.setAttribute('aria-label',btn.title);
    btn.setAttribute('aria-pressed', String(i===current));
  });
}
byId('all-art').innerHTML=diagram(examples[2]);
byId('exact-art').innerHTML=diagram(examples[1]);
byId('gap-art').innerHTML=diagram(examples[3]);
byId('book-art').innerHTML=diagram(examples[0]);

const copies = Array.from(document.querySelectorAll('[data-zh]'),el=>[el,el.textContent]);
const labels = Array.from(document.querySelectorAll('[data-label]'),el=>[el,el.getAttribute('aria-label')]);
const atlasLinks = Array.from(document.querySelectorAll('a[href^="atlas/"]'),el=>[el,new URL(el.href)]);
const langs = Array.from(document.querySelectorAll('[data-lang]'));
function localize(){
  const lang=sfLocale.value, zh=lang==='zh';
  document.documentElement.lang=zh?'zh-CN':'en';
  document.title=zh?'SparseFlag · 二部图的 Turán 指数':'SparseFlag · Bipartite Turán exponents';
  for(const [el,en] of copies) el.textContent=zh?el.dataset.zh:en;
  for(const [el,en] of labels) el.setAttribute('aria-label',zh?el.dataset.label:en);
  for(const [el,url] of atlasLinks) {
    url.searchParams.set('lang',lang);
    el.href=url.href;
  }
  langs.forEach(b => b.setAttribute('aria-pressed',String(b.dataset.lang===lang)));
  showExample();
}
langs.forEach(b=>b.addEventListener('click',()=>sfLocale.choose(b.dataset.lang)));
sfLocale.onChange(localize);
localize();

// One request per page load. Language and graph changes do not reload the page.
async function countProjectView() {
  if (location.origin !== 'https://xliu2022.github.io' ||
      !['/SparseFlag/', '/SparseFlag/index.html'].includes(location.pathname)) return;
  try {
    const response = await fetch('https://countapi.mileshilliard.com/api/v1/hit/xliu2022_github_io_sparseflag', {
      credentials: 'omit', referrerPolicy: 'no-referrer', cache: 'no-store', keepalive: true
    });
    if (!response.ok) return;
    const {value} = await response.json();
    const views = Number(value);
    if (!Number.isSafeInteger(views) || views < 1) return;
    const counter = byId('project-views');
    counter.textContent = String(views);
    counter.hidden = false;
  } catch {
    // An unavailable counter leaves the corner blank.
  }
}
if (document.prerendering) document.addEventListener('prerenderingchange', countProjectView, {once:true});
else countProjectView();
