'use strict';
// One language preference shared by the project page and the atlas.
const sfLocale = (()=>{
 const key='sparseflag.workbench.language', valid=x=>x==='zh'||x==='en';
 const query=new URLSearchParams(location.search).get('lang');
 function read(){try{return localStorage.getItem(key)}catch{return null}}
 function save(value){try{localStorage.setItem(key,value)}catch{}}
 const saved=read();
 let active=valid(query)?query:valid(saved)?saved:/^zh/i.test(navigator.language)?'zh':'en';
 let update=()=>{}, channel;
 try{if(location.protocol!=='file:')channel=new BroadcastChannel(key)}catch{}
 function apply(lang){
  if(!valid(lang)||lang===active)return;
  active=lang;
  try{
   const target=new URL(location.href);
   target.searchParams.set('lang',active);
   history.replaceState(history.state,'',target.href);
  }catch{}
  update(active);
 }
 function choose(lang){
  if(!valid(lang))return;
  save(lang);apply(lang);channel?.postMessage(lang);
 }
 if(valid(query)&&read()!==active)choose(active);
 window.addEventListener('storage',e=>{if(e.key===key)apply(read()||e.newValue)});
 if(channel)channel.onmessage=e=>apply(read()||e.data);
 window.addEventListener('pageshow',e=>{if(e.persisted)apply(read())});
 return {get value(){return active},choose,onChange(fn){update=fn}};
})();
