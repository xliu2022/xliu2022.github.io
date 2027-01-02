'use strict';
const $=id=>document.getElementById(id), {data,layouts,lemmas}=atlasData;
const icd={info:'M12 11v5m0-9v.3M22 12a10 10 0 1 1-20 0 10 10 0 0 1 20 0',search:'M16 16l5 5M18 10a8 8 0 1 1-16 0 8 8 0 0 1 16 0',download:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',grid:'M3 3h7v7H3zM14 3h7v7h-7zM3 14h7v7H3zM14 14h7v7h-7z',list:'M4 5h1m4 0h12M4 12h1m4 0h12M4 19h1m4 0h12',check:'M8 12l3 3 5-6M22 12a10 10 0 1 1-20 0 10 10 0 0 1 20 0',gap:'M6 6v12M18 6v12M6 12h12',close:'M5 5l14 14M19 5 5 19',copy:'M8 8h12v13H8zM4 16V3h12',book:'M12 6C9 4 5 4 2 4v15q5-1 10 1 4-2 10-1V4q-6 0-10 2v14'};
const icon=(n,w=18)=>'<svg aria-hidden="true" width="'+w+'" height="'+w+'" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="'+icd[n]+'"/></svg>';
document.querySelectorAll('[data-icon]').forEach(i=>i.innerHTML=icon(i.dataset.icon));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=n=>n.toLocaleString('en-US'),frac=s=>s.split('/').map(Number),val=s=>{const [a,b=1]=frac(s);return a/b};
const fsub=s=>String(s).replace(/\d/g,n=>'₀₁₂₃₄₅₆₇₈₉'[n]);
const fav=['cube','Prism6_cyclic','C8','K33','extras-C6','F01','F03','C10','F04','F07','R08-A03','C4','R05-A08','C12','F09','C14'];
const zhTitles={"33.1":"由子图包含关系转移上界","34.1":"路径归约","35.1":"从四圈出发的扩张次序","35.2":"圈上的单点更新","35.3":"加权圈的边际分布","36.1":"两种扩张次序","37.1":"反射证书","37.2":"由边的折叠序列估计密度","37.3":"两步传播","37.5":"由一次碰撞推出指数界","37.6":"从一般宿主图归约","37.7":"反射法的推论","38.1":"相交迹估计","38.2":"集合相交产生的碰撞","38.3":"两侧集合大小相等的情形","38.5":"矩形与一次提升","39.1":"各分支的界如何合并","39.2":"原有的辐条规则","39.3":"多种扩张次序共用同一宿主图","39.4":"同一张图的两个割","39.5":"用各分支独有的坐标扩张","40.1":"分批分解","40.2":"闭合更新","41.1":"给出下界的子图与构造","41.3":"固定一条边的密度检验","41.5":"密度搜索","41.6":"全局筛选","42.1":"联合抽样的次序","42.2":"联合扩张","42.3":"边际分布保持不变","42.5":"任意一个已有的像","43.1":"半圈扩张","44.1":"弧段扩张","44.4":"有序粘合","44.5":"有序粘合的叶节点上界","45.1":"候选上界","45.2":"路径配对","45.3":"中心换根","45.4":"加权估计","45.5":"局部计数界的最优性","47.1":"16 个历史算例的上界","48.1":"21 个盲测算例的上界","49.1":"固定计算预算下的 14 个上界","50.1":"基础图与叶顶点的恢复","50.2":"保持奇偶性的路径替换","50.3":"奇长路压缩","50.4":"转移中使用的两个立方体上界","51.1":"共用一张近正则二部宿主图","51.2":"同态计数与正项抵消","51.3":"碰撞、包络与固定点","51.4":"一个邻域覆盖","51.5":"两个邻域覆盖","51.6":"每个分支的有限对偶证书","52.1":"矩形的条件分布","52.2":"圈袋与半圈碰撞","52.3":"共享标号与穷尽所有情形","53.1":"联合更新的分布","53.2":"折叠与冠图密度","53.3":"对互不包含的集合取条件分布","53.4":"带保护条件的更新","53.5":"无保护条件时的删除估计","54.1":"证书所确认的结论","55.1":"W020 的两个短列表与一条边的链接图","56.1":"已存档的联合抽样方案","57.1":"立方体的三种扩张次序与两个线性规划","58.1":"固定基准算例引用的文献上界","59.1":"合并已审查的原有上界与独立估计","5":"边的链接图与度数归约","28.2":"分批扩张","29.2":"联合补全","29.4":"折叠不等式","36.bridge":"应用四圈估计前的衔接步骤","45.light":"有界度与重团的排除","29.3":"无权情形的损失","45.paths":"轻三边路","45.mass":"加权总量的匹配与拉姆齐论证","48.batch":"秩为三的扩张次序与原完全二部图","48.spokes":"一个全邻接中心与单独计数","48.path":"第 36.1 节的单点更新与保持平稳分布的逐点扫描","48.block":"冠图更新与八个单射","48.child":"第 6、11–13、15、20 章的四个子论证","48.residual":"K070 中秩为三的子论证","49.crown":"冠图上的九个联合扩张","49.star":"五份四根证书","49.host":"辅助四圈约束与单个有效乘子"};
const tr=(zh,en)=>sfLocale.value==='en'?en:zh;
const titlePair=['二部图 Turán 指数图谱','Atlas of Turán Exponents for Bipartite Graphs'];
const statuses={tight:['指数已确定','Exact'],gap:['仍有差距','Gap'],any:['全部','All']};
const pagerNames={previous:['上一页','Previous'],next:['下一页','Next']};
const alias={
 cube:['立方体 Q₃','Cube Q₃'], Prism6_cyclic:['六棱柱','Hexagonal prism'], K33:['K₃,₃','K₃,₃'],
 'extras-C6':['六边形 C₆','Hexagon C₆'], C4:['四边形 C₄','Square C₄'], C8:['八边形 C₈','Octagon C₈'],
 C10:['十边形 C₁₀','10-cycle C₁₀'], C12:['十二边形 C₁₂','12-cycle C₁₂'], C14:['十四边形 C₁₄','14-cycle C₁₄'],
 crown5:['冠图 H₅','Crown graph H₅'],bouquet_68:['共点的六圈和八圈','C₆ and C₈ sharing a vertex'],
 'F01':['立方体外接一条路','Cube with an extra path'],
 'R13-B03':['九点图的边细分','Subdivided nine-vertex graph'],
 'R12-C01':['十四点三正则图的细分','Subdivision of a cubic graph on 14 vertices'],
 'R07-B09':['含七边长路的细分图','Subdivision with a seven-edge path'],
 'R05-A01':['两端各接一个八圈','Two eight-cycles with connecting paths'],
 'R04-B02':['双立方体删去公共边','Two cubes without their shared edge'],
 'R04-A06':['缺一边的 K₅ 细分图','Subdivision of K₅ minus an edge'],
 'R03-A02':['带根树的幂','Rooted tree power'],
 'R03-C01':['带根树幂的扩张','Extended rooted tree power'],
 'R07-C04':['十点三正则图的细分','Subdivision of a cubic graph on 10 vertices'],
 'R08-A03':['不等长细分的 K₃,₃','Uneven subdivision of K₃,₃'],
 'R08-A05':['不等长细分的四面体','Uneven tetrahedron subdivision'],
 'Arc35':['三条路共用两端','Three paths with common ends']
};
const labelOf=r=>r.names?tr(...r.names):r.short;
const sizeOf=r=>tr(r.N+' 个顶点 · '+r.edges.length+' 条边',r.N+' vertices · '+r.edges.length+(r.edges.length===1?' edge':' edges'));
const citeZh=s=>s.replaceAll('Theorem ','定理 ').replaceAll('Even cycle bound','偶圈上界');
function norm(s){return s.normalize('NFKC').toLowerCase().replace(/[，,，\s_{}]/g,'')}
const byNum=Object.create(null),classes=data;
for(const r of classes){
    const featured=fav.find(x=>r.aliases.includes(x));
    const famous=featured&&alias[featured]?featured:null;
    r.short=r.id.replace(/^(history|blind\d+)\//,'');
    r.famous=famous;
    const id=famous||r.aliases.find(k=>Object.hasOwn(alias,k));
    r.names=alias[id];r.title=labelOf(r);
    r.rows=r.m.split('/');r.h=r.rows.length;r.w=r.rows[0].length;r.N=r.w+r.h;r.edges=[];
    r.rows.forEach((row,i)=>Array.from(row).forEach((x,j)=>{if(x==='1')r.edges.push([i,r.h+j])}));
    r.tight=!!r.x||r.u===r.lo;r.low=r.x||r.lo;r.logf=r.log&&r.log!=='0';r.cls=r.tight?'green':'blue';
    r.gap=val(r.u)-val(r.low);
    r.rank=featured?fav.indexOf(featured):500+Number(r.n);
    const extra=famous==='K33'?'完全二部图|complete bipartite graph|K3,3':famous==='cube'?'cube|q3|方体':famous==='Prism6_cyclic'?'prism6|hexagonal prism|六棱柱':'';
    r.search=norm([...(r.names||[]),r.short,r.id,...r.aliases,r.caseid,r.cite,citeZh(r.cite),r.theorem,extra].join('|'));
    for(const key of [r.n,...r.oldNumbers])byNum[key]=r;
}
const rank=(a,b)=>a.rank-b.rank||Number(a.n)-Number(b.n);
const sorters={featured:rank,n:(a,b)=>a.N-b.N||rank(a,b),e:(a,b)=>a.edges.length-b.edges.length||rank(a,b),gap:(a,b)=>a.gap-b.gap||rank(a,b),up:(a,b)=>val(a.u)-val(b.u)||rank(a,b),id:(a,b)=>a.short.localeCompare(b.short,'en',{numeric:true})||rank(a,b)};
const fill=(key,items)=>items.forEach(value=>$(key).add(new Option(value,value)));
fill('vertices',[...new Set(classes.map(r=>r.N))].sort((a,b)=>a-b));
fill('upper',[...new Set(classes.map(r=>r.u))].sort((a,b)=>val(a)-val(b)));
function langButtons(){
 return '<div class="sfLang" role="group" aria-label="'+tr('界面语言','Language')+'">'+
  [['zh','zh-CN','中文'],['en','en','English']].map(([v,code,s])=>'<button type="button" lang="'+code+'" aria-pressed="'+(sfLocale.value===v)+'" data-lang="'+v+'">'+s+'</button>').join('')+'</div>';
}
function localize(){
 const set=(id,...labels)=>$(id).textContent=tr(...labels);
 const aria=(el,...labels)=>el.setAttribute('aria-label',tr(...labels));
 const select=(id,zh,en,label)=>{
  aria($(id),zh,en);
  for(const opt of $(id).options)opt.textContent=opt.value?label(opt.value):tr(zh,en);
 };
 document.documentElement.lang=tr('zh-CN','en');
 document.title=tr(...titlePair)+' · SparseFlag';
 $('pageTitle').innerHTML=tr(...titlePair).replace('Turán','<span>Turán</span>');
 $('language').innerHTML=langButtons();
 set('aboutText','数据说明','About');
 set('home','项目主页','Project home');
 $('home').href=$('project').href='../?lang='+sfLocale.value;
 aria($('project'),'SparseFlag 项目主页','SparseFlag project home');
 set('lead','绿色表示上下界相同，蓝色表示仍有差距。选择图形可查看矩阵和证明出处。','Green marks matching bounds. Blue marks a gap. Select a graph to see its matrix and proof references.');
 set('sourceText','数据来源 · 《数学基础》证明索引','Source · Mathematical Foundations of SparseFlag, proof index');
 aria(document.querySelector('.tabs'),'上下界筛选','Filter by bound status');
 set('labelAll',...statuses.any);set('labelTight',...statuses.tight);set('labelGap',...statuses.gap);
 $('q').placeholder=tr('搜图名、编号、分数或矩阵','Name, ID, fraction or matrix');
 $('q').setAttribute('aria-label',$('q').placeholder);
 select('vertices','顶点数','Vertices',s=>tr(s+' 个顶点',s+' vertices'));
 select('upper','指数上界','Upper bound',s=>tr('上界 ','Upper ')+s);
 const orders={featured:['精选图优先','Featured first'],n:['顶点从少到多','Fewest vertices'],e:['边从少到多','Fewest edges'],up:['上界从低到高','Lowest upper bound'],gap:['差距从小到大','Smallest gap'],id:['按编号排序','Graph ID']};
 select('order','排序','Sort by',key=>tr(...orders[key]));
 for(const [key,zh,en] of [['grid','看图','Grid view'],['list','列表','List view']]){
  aria($(key),zh,en);$(key).title=tr(zh,en);
 }
 set('reset','清除筛选','Clear filters');
 document.querySelector('label[for="perPage"]').textContent=tr('每页','Per page');
 select('perPage','每页显示图类数','Classes per page',n=>n+tr(' 类',''));
 aria($('cards'),'图谱','Graph atlas');
 aria($('quickPage'),'翻页','Page navigation');aria($('pager'),'分页','Result pages');
 aria($('backPage'),...pagerNames.previous);aria($('nextPage'),...pagerNames.next);
 for(const r of classes)r.title=labelOf(r);
}
function ring(n,radius,start=-Math.PI/2,stretch=1){
 return Array.from({length:n},(_,i)=>[100+radius*stretch*Math.cos(start+2*Math.PI*i/n),67+radius*Math.sin(start+2*Math.PI*i/n)]);
}
function adjacency(r){
 const a=Array.from({length:r.N},()=>[]);
 for(const [i,j] of r.edges){a[i].push(j);a[j].push(i)}
 return a;
}
function coords(r){
 if(r.pos)return r.pos;
 let a=adjacency(r),n=r.N,pts=Array(n),part=n/2;
 if(r.famous==='cube'||r.famous==='Prism6_cyclic'){
  const k=part,outer=k===4?[[31,39],[132,39],[132,134],[31,134]]:ring(6,66,0,1.33);
  const inner=k===4?outer.map(([x,y])=>[x+39,y-39]):ring(6,33,0,1.33);
  const test=Array.from({length:n},(_,i)=>[Math.floor(i/k)*k+(i+1)%k, Math.floor(i/k)*k+(i+k-1)%k,(i+k)%n]);
  const ids=[],used=new Set();
  function search(i){
   if(i===n)return true;
   for(const v of i?a[i===k?ids[0]:ids[i-1]]:[0]){
    if(used.has(v)||ids.some((w,j)=>test[i].includes(j)!==a[v].includes(w)))continue;
    ids.push(v);used.add(v);if(search(i+1))return true;used.delete(v);ids.pop();
   }return false;
  }
  if(search(0)){ids.forEach((v,i)=>pts[v]=outer.concat(inner)[i]);return r.pos=pts}
 }
 if(a.every(nei=>nei.length===2)){
   const xy=ring(n,n===4?86:66,n===4?Math.PI/4:(n===6?0:-Math.PI/2));let v=0,p=-1;
   for(let i=0;i<n&&!pts[v];i++){pts[v]=xy[i];[p,v]=[v,a[v].find(u=>u!==p)]}
   if(pts.filter(Boolean).length===n)return r.pos=pts;
 }
 if(r.edges.length===r.h*r.w&&Math.max(r.h,r.w)<8){
    return r.pos=Array.from({length:n},(_,i)=>[i<r.h?32:168,i<r.h?(r.h===1?67:5+i*124/(r.h-1)):(r.w===1?67:5+(i-r.h)*124/(r.w-1))]);
 }
 return r.pos=layouts[r.m];
}
function isLit(r,i,j){
 if(r.kind==='C4'||r.kind==='C6'||r.kind==='cycle'){
  const s=r.v.indexOf(i),t=r.v.indexOf(j);
  return s>=0&&t>=0&&[1,r.v.length-1].includes(Math.abs(s-t));
 }
 return r.v.includes(i)&&r.v.includes(j);
}
function plot(r,how='card'){
 let labeled=how==='bi'||how==='lower',dim=labeled?Math.max(260,Math.max(r.h,r.w)*22+12):166;
 const places=(m,i)=>m===1?dim/2:20+i*(dim-40)/(m-1);
 let pt=labeled?Array.from({length:r.N},(_,i)=>i<r.h?[60,places(r.h,i)]:[260,places(r.w,i-r.h)]):coords(r).map(([x,y])=>[x+14,y+16]);
 const green=r.tight,stroke=green?'#2d906c':'#4a77bd',left=green?'#0d674d':'#214c91',right=green?'#1caf7c':'#4e97e6';
 const wid=labeled?320:228,strokeW=how==='lower'?1.75:labeled?1.45:r.edges.length>21?1.42:2.05;
 let out='<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="'+esc(r.title+' · '+sizeOf(r))+'" viewBox="0 0 '+wid+' '+dim+'">';
 const low=how==='lower';
 for(const [i,j] of (low?[...r.edges].sort((a,b)=>Number(isLit(r,...a))-Number(isLit(r,...b))):r.edges)){
    const lit=low&&isLit(r,i,j);
    out+='<path d="M'+pt[i].join(' ')+'L'+pt[j].join(' ')+'" stroke="'+(lit?'#b65616':low?'#c3d0df':stroke)+'" stroke-width="'+(lit?2.8:strokeW)+'" opacity="'+(lit?1:low?.55:r.N>22?.67:.87)+'"/>';
 }
 pt.forEach(([x,y],i)=>{
   const L=i<r.h,k=L?'R'+(i+1):'C'+(i+1-r.h);
   out+='<circle cx="'+x+'" cy="'+y+'" r="'+(labeled?5.9:r.N>20?4.2:r.N>13?4.9:6.2)+'" fill="'+(low&&r.v.includes(i)?'#bd591d':L?left:right)+'" stroke="#fff" stroke-width="1.5"><title>'+k+'</title></circle>';
   if(labeled)out+='<text x="'+(L?45:275)+'" y="'+(y+4.6)+'" text-anchor="'+(L?'end':'start')+'" font-size="13" font-family="sans-serif" fill="#253f56">'+k+'</text>';
 });
 return out+'</svg>';
}
const pill=r=>{
 const label=tr(...statuses[r.tight?'tight':'gap']);
 return '<span class="pill" title="'+label+'">'+icon(r.tight?'check':'gap',16)+label+'</span>';
};
const eq=r=>'<span class="bound'+(r.u.length+r.low.length>10?' long':'')+'">'+(r.tight?'<em>α</em> = '+r.u:r.low+' ≤ <em>α</em> <span class="upperValue">≤ '+r.u+'</span>')+(r.logf?'<sup title="'+tr('原估计含对数因子','The edge bound includes a logarithmic factor')+'">∗</sup>':'')+'</span>';
function card(r){
 const title=esc(r.title+' · #'+r.n);
 return '<button type="button" class="card '+r.cls+'" data-open="'+r.n+'" title="'+title+'"><span class="top"><span class="name">'+esc(r.title)+'</span>'+pill(r)+'</span><span class="mini">'+plot(r)+'</span><span class="meta"><span>'+sizeOf(r)+'</span></span>'+eq(r)+'</button>';
}
const sizes=[24,60,120,240], preference='SparseFlag.atlas.pageSize';
let size=60;
try{const saved=Number(localStorage.getItem(preference));if(sizes.includes(saved))size=saved}catch{}
$('perPage').value=String(size);
let filter='any',page=1,results=[],selected=null,how='net',backTo=null;
function matches(r,q){
 if(!q)return true;if(q==='q3'||q==='cube')return r.famous==='cube';if(q==='prism6'||q==='六棱柱'||q==='hexagonalprism')return r.famous==='Prism6_cyclic';
 if(/^\d+\/\d+$/.test(q)&&!(/^[01]+\/[01]+$/.test(q)))return q===r.u||q===r.low;
 if(/^[01]+(\/[01]+)+$/.test(q))return q===r.m||r.oldMatrices.includes(q);
 return r.search.includes(q)||(q.startsWith('#')&&byNum[q.slice(1)]===r);
}
function render(resetPage=true){
 const q=norm($('q').value),n=$('vertices').value,u=$('upper').value;
 const arr=classes.filter(r=>(!n||r.N===+n)&&(!u||r.u===u)&&matches(r,q));
 const tight=arr.filter(r=>r.tight).length;
 $('nAll').textContent=fmt(arr.length);$('nTight').textContent=fmt(tight);$('nGap').textContent=fmt(arr.length-tight);
 document.querySelectorAll('[data-status]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.status===filter)));
 results=arr.filter(r=>filter==='any'||(filter==='tight')===r.tight).sort(sorters[$('order').value]);
 $('reset').hidden=!(q||n||u||filter!=='any'||$('order').value!=='featured');
 if(resetPage)page=1;
 if(ready)updateURL(selected,how);
 drawPage();
}
function drawPage(){
 const last=Math.max(1,Math.ceil(results.length/size));page=Math.min(last,Math.max(1,page));
 $('quickPage').hidden=last<=1;
 $('pageCount').textContent=page+' / '+last;
 $('backPage').disabled=page===1;
 $('nextPage').disabled=page===last;
 const start=(page-1)*size,cur=results.slice(start,start+size);
 const range=results.length?fmt(start+1)+'–'+fmt(start+cur.length)+' / ':'';
 $('status').textContent=range+fmt(results.length)+tr(' 类图',results.length===1?' class':' classes')+
  (cur.some(r=>r.logf)?tr('　∗ 估计含对数因子',' · ∗ Logarithmic factor'):'');
 $('cards').innerHTML=cur.map(card).join('')||'<div class="empty"><p>'+tr('没有符合这些条件的记录。','No graphs match these filters.')+'</p><button class="plain" id="emptyReset">'+tr('清除筛选','Clear filters')+'</button></div>';
 const btn=(n,k)=>'<button data-page="'+n+'" '+(n<1||n>last?'disabled':n===page?'aria-current="page"':'')+'>'+k+'</button>';
 let s=btn(page-1,tr(...pagerNames.previous)),prev=0;
 const nums=[...new Set([1,...[page-1,page,page+1,page===1?3:0,page===last?last-2:0].filter(i=>i>0&&i<=last),last])].sort((a,b)=>a-b);
 for(const k of nums){if(k>prev+1)s+='<span>…</span>';s+=btn(k,k);prev=k}
 $('pager').innerHTML=last<=1?'':s+btn(page+1,tr(...pagerNames.next));
}
function reset(){
 $('q').value=$('vertices').value=$('upper').value='';$('order').value='featured';filter='any';render();
}
$('perPage').onchange=()=>{
 const target=Number($('perPage').value);
 if(!sizes.includes(target))return;
 page=1+Math.floor((page-1)*size/target);
 size=target;try{localStorage.setItem(preference,String(size))}catch{}
 drawPage();
};
$('backPage').onclick=()=>{if(page>1){--page;drawPage()}};
$('nextPage').onclick=()=>{if(page*size<results.length){++page;drawPage()}};
$('reset').onclick=reset;
$('q').oninput=()=>render();
for(const k of ['vertices','upper','order'])$(k).onchange=()=>render();
for(const b of document.querySelectorAll('[data-status]'))b.onclick=()=>{filter=b.dataset.status;render()};
for(const id of ['grid','list'])$(id).onclick=()=>{$('cards').classList.toggle('rows',id==='list');for(const k of ['grid','list'])$(k).setAttribute('aria-pressed',String(id===k))};
$('pager').onclick=e=>{const b=e.target.closest('button');if(b){page=+b.dataset.page;drawPage();$('toolbar').scrollIntoView({block:'start'});$('cards').querySelector('button')?.focus({preventScroll:true})}};

const modal=$('modal');
function updateURL(record,mode,push=false){
 const url=new URL(location.href);
 const set=(k,v)=>v?url.searchParams.set(k,v):url.searchParams.delete(k);
 if(url.searchParams.has('lang'))set('lang',sfLocale.value);
 set('status',filter==='any'?null:filter);
 set('record',record?.n);
 set('view',record&&mode!=='net'?mode:null);
 // Free-text searches and unpublished matrices stay in the browser.
 if(url.searchParams.has('q')&&url.searchParams.get('q')!==$('q').value)set('q',null);
 if(push)history.pushState({graph:true},'',url);
 else if(url.href!==location.href)history.replaceState(history.state,'',url);
}
function locateGraph(){
 const params=new URLSearchParams(location.search);
 const row=byNum[params.get('record')],mode=params.get('view');
 if(row)openRow(row,['matrix','bi','net'].includes(mode)||mode==='lower'&&row.v.length?mode:'net');
 else {if(modal.open)modal.close();updateURL(null)}
}
window.addEventListener('popstate',locateGraph);
const online=location.protocol==='http:'||location.protocol==='https:';
const book='../docs/SparseFlag-V1.0-Foundations.pdf';
function head(s){
 return '<div class="modalHead"><h2 id="title">'+esc(s)+'</h2>'+langButtons()+'<button class="close" aria-label="'+tr('关闭','Close')+'" data-close>'+icon('close',21)+'</button></div>';
}
function show(s,small=false){
 modal.classList.toggle('small',small);$('detail').innerHTML=s;
 if(!modal.open)modal.showModal();
 modal.scrollTop=0;modal.querySelector('[data-close]').focus({preventScroll:true});
}
function refs(r){
 return [...new Set([r.theorem,...r.refs.split(' ')].filter(Boolean))].map(k=>{
  const t=lemmas[k];if(!t)return '<span>'+esc(k)+'</span>';
  const chapter=['5','36.bridge','45.paths','45.mass','45.light'].includes(k);
  const s=esc(k)+' · '+tr((chapter?'章首 · ':'')+'第 '+t[0]+' 页',(chapter?'Chapter opening · ':'')+'p. '+t[0]);
  const title=esc(tr(zhTitles[k]||t[1],t[1]));
  return online?'<a target="_blank" rel="noopener" href="'+book+'#page='+(+t[0]+4)+'"><strong>'+s+'</strong><span>'+title+'</span></a>':'<span title="'+title+'">'+s+'</span>';
 }).join('');
}
function lowerText(r){
 if(r.kind==='cycle')return 'C'+String(r.v.length).replace(/[0-9]/g,n=>'₀₁₂₃₄₅₆₇₈₉'[n])+' · '+tr(r.cycleRef.zh,r.cycleRef.en);
 if(r.kind==='alteration'){
  const a=r.v.length,b=r.edges.filter(([i,j])=>isLit(r,i,j)).length;
  return tr('随机图删边构造','Random graph with edge deletion')+' · 2 − ('+a+' − 2)/('+b+' − 1) = '+r.lo;
 }
 return ({C4:'C₄',C6:'C₆',K33:'K₃,₃',linear:tr('线性构造','Linear construction')})[r.kind]||'';
}
function drawBig(){
 const r=selected;
 $('large').innerHTML=how==='matrix'?'<pre>'+r.rows.join('\n')+'</pre>':plot(r,how);
 $('figcaption').textContent=({
   net:sizeOf(r)+tr('。深色和浅色顶点分属两侧。','. Dark and light vertices mark the two parts.'),
   bi:tr('左侧 R 对应矩阵的行，右侧 C 对应列。','R labels the rows on the left and C labels the columns on the right.'),
   lower:lowerText(r),
   matrix:tr('矩阵有 '+r.h+' 行、'+r.w+' 列。1 表示有边，0 表示无边。',r.h+' rows × '+r.w+' columns. A 1 marks an edge and a 0 marks a nonedge.')
 })[how];
 for(const b of modal.querySelectorAll('[data-how]'))b.setAttribute('aria-pressed',String(b.dataset.how===how));
 $('saveFig').hidden=how==='matrix';
 $('linkBox')?.remove();
 updateURL(r,how);
}
function openRow(r,mode='net'){
 selected=r;how=mode;
 let s=head(r.title)+'<div class="detailBody"><div class="fig"><div class="switcher">';
 const views=[['net','结构图','Structure'],['bi','二部图','Bipartite'],['lower','下界子图','Lower bound'],['matrix','矩阵','Matrix']];
 for(const [v,zh,en] of views){
    if(v==='lower'&&!r.v.length)continue;
    s+='<button data-how="'+v+'">'+tr(zh,en)+'</button>';
 }
 s+='</div><div id="large" class="big"></div><div class="read" id="figcaption"></div><div class="actions"><button class="plain" id="copy">'+icon('copy',16)+tr('复制矩阵','Copy matrix')+'</button><button id="saveFig" class="plain">'+icon('download',16)+tr('保存图形','Save graph')+'</button><button id="share" class="plain">'+tr('复制链接','Copy link')+'</button></div>';
 const solveURL='../web/?lang='+sfLocale.value+'#graph='+encodeURIComponent(r.m)+'&d=14&B=100';
 s+='<div class="read"><a class="link" href="'+esc(solveURL)+'" target="_blank" rel="noopener">'+tr('用 Web 版打开这张图','Open this graph in SparseFlag Web')+' ↗</a></div></div>';
 s+='<div class="proof '+r.cls+'"><div class="summaryBounds"><div class="split">'+pill(r)+'<span class="badge">#'+r.n+'</span></div>'+eq(r);
 if(r.logf)s+='<p>∗ '+tr('原上界含有 ','The edge bound includes ')+'(log n)<sup>'+esc(r.log)+'</sup>'+tr('。引用边数估计时请保留这个因子。','. Keep this factor when citing the edge bound.')+'</p>';
 s+='</div>';
 if(r.v.length)s+='<button class="link" id="linkLower">'+tr('下界子图','Lower-bound subgraph')+' · '+esc(lowerText(r))+'</button>';
 else s+='<p>'+esc(lowerText(r))+'</p>';
 if(r.kind==='alteration'){
  const reference=tr('定理 41.1','Theorem 41.1');
  s+='<div class="read">'+(online?'<a target="_blank" rel="noopener" href="'+book+'#page=233">'+reference+'</a>':reference+tr(' · 第 229 页',' · p. 229'))+'</div>';
 }
 if(r.cycleRef)s+='<div class="read"><a href="https://arxiv.org/abs/'+esc(r.cycleRef.arxiv)+'" target="_blank" rel="noopener noreferrer">'+esc(r.cycleRef.reference)+'</a></div>';
 s+='<h3>'+tr('证明出处','Proof references')+'</h3>';
 if(r.cite)s+='<p class="read">'+esc(tr(citeZh(r.cite),r.cite))+'</p>';
 if(r.refs||r.theorem)s+='<div class="read">'+tr('《数学基础》','Mathematical Foundations of SparseFlag')+
  (online?tr(' · PDF',' · PDF'):tr('，下列编号对应书中印刷页。','. Page numbers refer to the printed edition.'))+'</div><div class="refs">'+refs(r)+'</div>';
 s+='</div></div>';
 show(s);drawBig();
}
function about(){
 selected=null;
 const total=classes.length,exact=classes.filter(r=>r.tight).length;
 const topics=[
  [['如何读指数','Reading the exponent'],
   ['α 表示 Turán 指数。立方体 Q₃ 的上下界为 3/2 ≤ α ≤ 8/5。六棱柱的上下界相同，写作 α = 3/2。','α denotes the Turán exponent. For the cube Q₃ the bounds are 3/2 ≤ α ≤ 8/5. For the hexagonal prism they coincide at α = 3/2.']],
  [['图类的划分','Graph classes'],
   ['如果两张图的矩阵经过行列重排或整体转置后相同，就归入同一类。共 '+fmt(total)+' 类，其中 '+fmt(exact)+' 类上下界相同，'+fmt(total-exact)+' 类仍有差距。',
   'Graphs belong to the same class if their matrices agree after permuting rows and columns or swapping the two parts. Of the '+fmt(total)+' classes, '+fmt(exact)+' have matching bounds and '+fmt(total-exact)+' still have a gap.']],
  [['默认排序','Default order'],
   ['前 '+fav.length+' 张为精选图，其余按证明索引序号排列。','The '+fav.length+' featured graphs appear first. The remaining classes follow the proof index.']],
  [['上下界的来源','Sources of the bounds'],
   ['上界取自 V1.0.1 对图谱矩阵的复算（d = 14，B = 100），并通过 A3 核验。下界单独核对子图和所引构造。星号表示边数估计含对数因子。点击图形可查看下界子图和证明出处。','Each upper bound passed A3 review on the displayed matrix at d = 14 and B = 100. Lower bounds use separate subgraph checks and cited constructions. An asterisk marks an edge bound with a logarithmic factor. Select a graph to see its lower-bound subgraph and proof references.']]
 ];
 const content=topics.map(([h,p])=>'<h3>'+tr(...h)+'</h3><p>'+tr(...p)+'</p>').join('');
 const reading=online?'<p><a href="'+book+'" target="_blank" rel="noopener">'+tr('阅读《数学基础》','Read Mathematical Foundations of SparseFlag')+'</a> · CC BY 4.0</p>':'';
 const credit=tr('Xizhi Liu（刘西之） · 软件 MIT · 文档 CC BY 4.0','Xizhi Liu · Code MIT · Documentation CC BY 4.0');
 show(head(tr('如何读这份图谱','About the atlas'))+'<div class="article">'+content+reading+'<p class="read">'+credit+'</p></div>',true);
}
function save(content,mime,name){
 let a=document.createElement('a'),url=URL.createObjectURL(new Blob([content],{type:mime}));
 a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),8000);
}
$('about').onclick=about;
$('cards').onclick=e=>{let target=e.target.closest('[data-open]');if(target){backTo=target;updateURL(byNum[target.dataset.open],'net',true);openRow(byNum[target.dataset.open])}else if(e.target.id==='emptyReset')reset()};
modal.onclose=()=>{
 if(new URL(location.href).searchParams.has('record')){
  if(history.state?.graph)history.back();else updateURL(null);
 }
 if(backTo?.isConnected)backTo.focus({preventScroll:true});
 backTo=null;selected=null;
};
modal.onclick=async e=>{
 const t=e.target.closest('button');
 if(e.target===modal||t?.hasAttribute('data-close')){modal.close();return}
 if(!t)return;
 if(t.dataset.how||t.id==='linkLower'){
  how=t.dataset.how||'lower';drawBig();if(t.id==='linkLower')$('large').scrollIntoView({block:'nearest'});return
 }
 if(t.id==='saveFig')save(plot(selected,how),'image/svg+xml','SparseFlag-V1.0.1-'+selected.n+'-'+how+'.svg');
 if(t.id==='share'){
   const url=new URL('./',location.href);
   url.searchParams.set('record',selected.n);
   if(how!=='net')url.searchParams.set('view',how);
   url.searchParams.set('lang',sfLocale.value);
   try{
     await navigator.clipboard.writeText(url.href);
     t.textContent=tr('已复制','Link copied');
     setTimeout(()=>t.textContent=tr('复制链接','Copy link'),1800);
   }catch{
     if(!t.isConnected)return;
     $('linkBox')?.remove();
     const field=document.createElement('input');field.id='linkBox';field.readOnly=true;
     field.setAttribute('aria-label',tr('图谱链接','Atlas link'));field.value=url.href;
     t.parentElement.after(field);field.select();
   }
 }
 if(t.id==='copy'){
   let ok=false;
   const row=selected;
   try{await navigator.clipboard.writeText(row.m);ok=true}catch(err){
     let ta=document.createElement('textarea');modal.append(ta);ta.value=row.m;ta.select();
     try{ok=document.execCommand('copy')}catch{}ta.remove()
   }
   if(!modal.open||selected!==row||!t.isConnected)return;
   if(!ok){how='matrix';drawBig();$('large').innerHTML='<textarea aria-label="'+tr('矩阵','Matrix')+'" readonly></textarea>';$('large').firstChild.value=selected.m;$('large').firstChild.select()}
   const old=t.innerHTML;t.textContent=ok?tr('矩阵已复制','Matrix copied'):tr('请手动复制','Copy manually');setTimeout(()=>t.innerHTML=old,1800);
 }
};
document.addEventListener('click',e=>{
 const button=e.target.closest('.sfLang button[data-lang]');
 if(button)sfLocale.choose(button.dataset.lang);
});
sfLocale.onChange(()=>{
 const active=document.activeElement, dialog=modal.open, y=modal.scrollTop;
 const action=active?.dataset?.how, id=active?.id, lang=!!active?.dataset?.lang;
 const focusRow=active?.closest('[data-open]')?.dataset.open;
 const returnTo=backTo?.dataset?.open;
 localize();render(false);
 if(returnTo)backTo=$('cards').querySelector('[data-open="'+returnTo+'"]');
 if(dialog){
  if(selected)openRow(selected,how);else about();
  modal.scrollTop=y;
 }
 const root=dialog?modal:$('language');
 const target=lang?root.querySelector('[data-lang="'+sfLocale.value+'"]'):
  action?modal.querySelector('[data-how="'+action+'"]'):
  focusRow?$('cards').querySelector('[data-open="'+focusRow+'"]'):id?$(id):null;
 if(target&&target!==active)target.focus({preventScroll:true});
});
let ready=false;
const deep=new URLSearchParams(location.search);
if(['tight','gap'].includes(deep.get('status')))filter=deep.get('status');
if(deep.has('q'))$('q').value=deep.get('q');
localize();render();
ready=true;locateGraph();
