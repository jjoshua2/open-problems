
function embed(old){let a=old.words.map(w=>(w&16383)|((w>>14)<<15));return{...old,words:a}}
function census15(old,par){let n=15,pc=x=>{let v=0;while(x){x&=x-1;v++}return v},up=[],dn=[],newWords=[],hist={},groups=new Map,oldset=new Set(old.words);
for(let x=0;x<1<<n;x++){let c=pc(x);if(c!==5&&c!==6)continue;let p=0;for(let i=0;i<n;i++)if(x>>i&1)p^=par[i];(c===6?up:dn).push([x,p])}
for(let[u,p]of up)for(let[d,q]of dn){if(p!==q||!((u|d)&(1<<14))||!((u|d)&1))continue;let dis=0,pat=[];for(let k=0;k<n;k++){let v=(u>>k&1)+(d>>k&1);pat.push(v);dis+=Math.abs(v-(k<5?2:k===5?1:0));if(dis>4)break}if(dis>4)continue;let w=u|(d<<n);if(oldset.has(w))throw Error();newWords.push(w);let key=pat.join(''),a=groups.get(key)||[];a.push(w);groups.set(key,a);let cf=(u&1)+(d&1),e=(u>>14&1)+(d>>14&1);let key2=[dis/2,cf,e].join(',');hist[key2]=(hist[key2]||0)+1}
let histGroup={};for(let a of groups.values())histGroup[a.length]=(histGroup[a.length]||0)+1;return {words:old.words.concat(newWords),newWords,groups:[...groups],hist,histGroup}}
