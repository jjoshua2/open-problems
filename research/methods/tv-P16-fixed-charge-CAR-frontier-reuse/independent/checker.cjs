function audit(author,expected){
 const assert=(x,m)=>{if(!x)throw Error(m)},pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 function graph(R,C){assert(R>=4&&C>=4,"alias guard");let N=R*C,E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let dx=Math.abs(i%C-j%C),dy=Math.abs(Math.floor(i/C)-Math.floor(j/C));dx=Math.min(dx,C-dx);dy=Math.min(dy,R-dy);if(dx+dy===1||dx===1&&dy===1)E.push({i,j,k:Number(dx===1&&dy===1)})}return{R,C,N,E,physical:E.filter(e=>!e.k)}}
 let weight=(e,a,b,signed)=>BigInt((e.k?(a&&b?3:2):(a&&b?2:3))*(signed&&e.i===0&&e.j===5&&a&&b?-1:1));
 let g=graph(4,4);assert(g.E.length===64&&g.physical.length===32,"actual graph");
 function literal(M,signed){
  const amp=m=>{let p=1n;for(let e of g.E)p*=weight(e,m>>>e.i&1,m>>>e.j&1,signed);return p};
  let states=[];function subset(start,remain,mask){if(remain===0){states.push(mask);return}for(let i=start;i<=16-remain;i++)subset(i+1,remain-1,mask|(1<<i))}subset(0,M,0);let Q=new Map(states.map(s=>[s,amp(s)])),D=0n,V=0n;
  for(let [s,a]of Q){D+=a*a;V+=a*a*BigInt(g.physical.filter(e=>(s&(1<<e.i))&&(s&(1<<e.j))).length)}
  let rows=[],K=0n;
  for(let e of g.physical){let {i,j}=e,v=0n,noCAR=0n,noEnd=0n,comp=0n,ordered=0,neg=0;let f=(1<<i)|(1<<j),mid=((1<<j)-1)^((1<<(i+1))-1),ext=(65535^mid^f);for(let [s,a]of Q){
   let y=s^f,av=a*amp(y),par=pop(s&mid)%2,sign=par?-1n:1n;noEnd+=sign*av;
   if(Number(!!(s&(1<<i)))===Number(!!(s&(1<<j))))continue;
   assert(Q.has(y),"charge");assert(av===a*Q.get(y),"literal amplitudes");
   let list=Array.from({length:16},(_,i)=>i).filter(i=>s&(1<<i)),from=s&(1<<i)?i:j,to=from===i?j:i,idx=list.indexOf(from);list.splice(idx,1);let before=list.filter(z=>z<to).length,car=(idx+before)%2;assert(par===car,"ordered CAR");let ce=(pop(s&ext)+M-1)%2;assert(ce===par,"outside parity");
   v+=sign*av;noCAR+=av;comp+=(ce?-1n:1n)*av;ordered++;neg+=car;
  }assert(v===comp,"complement");K-=v;rows.push({i,j,value:String(v),ordered,negativeCAR:neg,noCAR:String(noCAR),noEnd:String(noEnd),comp:String(comp)});}
  return {D:String(D),V:String(V),K:String(K),H:String(V+K),states:states.length,rows};
 }
 function plan(g,full=false){
  let last=Array.from({length:g.N},(_,i)=>i),by=Array.from({length:g.N},()=>[]),touch=Array.from({length:g.N},()=>[]);for(let e of g.E){by[e.j].push(e);last[e.i]=Math.max(last[e.i],e.j);touch[e.i].push(e);touch[e.j].push(e)}
  let steps=[];for(let t=0;t<g.N;t++){let before=Array.from({length:t},(_,i)=>i).filter(i=>last[i]>=t),append=before.concat(t),after=append.filter(i=>last[i]>t),size=2**append.length;
   let row={t,before,append,after,size,terms:by[t]};if(full){let map=new Map(append.map((x,i)=>[x,i]));row.pos=map;row.out=Array.from({length:size},(_,s)=>after.reduce((a,i,k)=>a+((s>>>map.get(i)&1)<<k),0));}steps.push(row)}
  let fullCount=steps.reduce((a,s)=>a+s.size,0),peak=Math.max(...steps.map(s=>s.append.length)),windows=g.physical.map(({i,j})=>{let incidents=touch[i].concat(touch[j]),lo=Math.min(i+1,j,...incidents.map(e=>e.j)),hi=Math.max(j,...incidents.map(e=>e.j));return{i,j,lo,hi,work:steps.slice(lo,hi+1).reduce((s,r)=>s+r.size,0),outSize:2**steps[hi].after.length}});
  return{steps,windows,fullCount,peak};
 }
 function census(R,C,M){let G=graph(R,C),p=plan(G),w=p.windows.reduce((a,r)=>a+r.work,0),j=p.windows.reduce((a,r)=>a+r.outSize*(M+1),0);return{R,C,n:M,peak:p.peak,full:p.fullCount,naive:p.fullCount*(1+G.physical.length),window:w,prefixSuffix:2*p.fullCount+w,joinSlots:j,upperCoefficientSlots:(2*p.fullCount+w)*(M+1)}}
 const cs=[census(4,4,5),census(6,6,13),census(8,8,32)];assert(JSON.stringify(cs)===JSON.stringify(expected.structuralOnly),"census");
 function transfer(M,signed){
 let p=plan(g,true),S=p.steps;
 const ar=(sz)=>Array.from({length:sz},()=>Array(M+1).fill(0n)),maskBit=(s,t,i)=>(s>>>t.pos.get(i))&1;
 function factors(t,assignment,edge=null,control="normal"){let z=1n,occ=0,bit=maskBit(assignment,t,t.t);
  if(edge&&control!=="omit-endpoint"&&t.t===edge.j&&maskBit(assignment,t,edge.i)===bit)return[0n,0];
  for(let f of t.terms){let a=maskBit(assignment,t,f.i),b=maskBit(assignment,t,f.j),h=weight(f,a,b,signed);if(edge){let flip1=f.i===edge.i||f.i===edge.j,flip2=f.j===edge.i||f.j===edge.j;z*=h*weight(f,a^Number(flip1),b^Number(flip2),signed)}else z*=h*h;if(!f.k)occ+=a*b;}
  if(edge&&control!=="omit-CAR"){let inSign=control==="complement-CAR"?t.t<edge.i||t.t>edge.j:t.t>edge.i&&t.t<edge.j;if(inSign&&bit)z=-z}return[z,occ];
 }
 function forward(t,F,V){let O=ar(2**t.after.length),ov=ar(2**t.after.length);let low=2**t.before.length-1;for(let s=0;s<t.size;s++){let u=maskBit(s,t,t.t),idx=s&low,y=t.out[s],[w,z]=factors(t,s);for(let c=0;c+u<=M;c++){let a=F[idx][c];if(a===0n)continue;O[y][c+u]+=a*w;ov[y][c+u]+=w*(V[idx][c]+a*BigInt(z))}}return[O,ov]}
 function backward(t,B,edge=null,mode="normal"){let O=ar(2**t.before.length),low=2**t.before.length-1;for(let s=0;s<t.size;s++){let u=maskBit(s,t,t.t),idx=s&low,y=t.out[s],[w]=factors(t,s,edge,mode);if(w===0n)continue;for(let c=0;c+u<=M;c++)if(B[y][c]!==0n)O[idx][c+u]+=w*B[y][c]}return O}
 let F=[ar(1)],V=ar(1),B=Array(17);F[0][0][0]=1n;for(let t of S){let[O,W]=forward(t,F.at(-1),V);F.push(O);V=W}B[16]=ar(1);B[16][0][0]=1n;for(let t=15;t>=0;t--)B[t]=backward(S[t],B[t+1]);let D=F[16][0][M];assert(D===B[0][0][M],"prefix/suffix coefficient");
 let rows=[],K=0n,ctr={"omit-CAR":0,"omit-endpoint":0,"complement-CAR-equal":0,"complement-shorter":0};
 for(let edge of p.windows){let{lo,hi}=edge,calc=mode=>{let a=lo,b=hi;if(mode==="complement-CAR"){a=edge.i>0?0:lo;b=edge.j<15?15:hi}let msg=B[b+1];for(let t=b;t>=a;t--)msg=backward(S[t],msg,edge,mode);let v=0n;for(let x=0;x<msg.length;x++)for(let c=0;c<=M;c++)v+=F[a][x][c]*msg[x][M-c];if(mode==="complement-CAR"&&M%2===0)v=-v;return[v,S.slice(a,b+1).reduce((a,t)=>a+t.size,0)]};let [v,w]=calc("normal"),[a]=calc("omit-CAR"),[b]=calc("omit-endpoint"),[c,cw]=calc("complement-CAR");assert(c===v,"complement");ctr["omit-CAR"]+=Number(a!==v);ctr["omit-endpoint"]+=Number(b!==v);ctr["complement-CAR-equal"]++;ctr["complement-shorter"]+=Number(cw<w);K-=v;rows.push({i:edge.i,j:edge.j,value:String(v),noCAR:String(a),noEnd:String(b),comp:String(c),lo,hi,work:w,joins:edge.outSize*(M+1)})}
 return{D:String(D),V:String(V[0][M]),K:String(K),H:String(V[0][M]+K),rows,control:ctr};
 }
 let all=[];for(let [M,signed] of [[5,false],[5,true],[4,false]]){let lit=literal(M,signed),t=transfer(M,signed),ref=M===5?expected.results.out[Number(signed)]:null;for(let k of ["D","V","K","H"])assert(lit[k]===t[k]&&(!ref||t[k]===ref.exact[k]),"raw "+k);let a=new Map(lit.rows.map(r=>[r.i+":"+r.j,r]));for(let r of t.rows){let z=a.get(r.i+":"+r.j);for(let k of ["value","noCAR","noEnd","comp"])assert(r[k]===z[k],"row "+k);if(ref){let ex=ref.exact.rows.find(x=>x.i===r.i&&x.j===r.j),lr=ref.literal.rows.find(x=>x.i===r.i&&x.j===r.j);for(let k of ["value","lo","hi","work","joins"])assert(r[k]===ex[k],"author transfer "+k);assert(z.ordered===lr.ordered&&z.negativeCAR===lr.negativeCAR,"literal counts")}}
 if(ref)assert(JSON.stringify(t.control)===JSON.stringify(ref.exact.control),"controls");else{assert(lit.D===expected.results.wrongCharge4.D&&lit.H===expected.results.wrongCharge4.H&&lit.states===expected.results.wrongCharge4.literalStates&&JSON.stringify(t.control)===JSON.stringify(expected.results.wrongCharge4.control),"wrong charge")}
 all.push({M,signed,lit,transfer:t});
 }
 let original=new Function(author.slice(0,author.lastIndexOf("console.log("))+"return {results:run(),structuralOnly:[census(4,4,5),census(6,6,13),census(8,8,32)]};")();assert(JSON.stringify(original)===JSON.stringify(expected),"author self replay");
 return{all,census:cs,authorSelfReplay:true};
}

if(typeof require!=="undefined"&&require.main===module){const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");let root=process.argv[2]||".",read=(f,s)=>{let b=fs.readFileSync(path.join(root,f));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==s)throw Error(f+" hash");return b.toString()};let a=read("checker.js","11cef925135acfc0283e4279f50713fd252210b1"),r=JSON.parse(read("results.json","54c2adb1df731bace8c482a3a018592db755f4e2"));console.log(JSON.stringify(audit(a,r),null,2));}
