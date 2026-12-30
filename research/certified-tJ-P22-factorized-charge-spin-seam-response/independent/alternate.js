function audit(trial,raw,merged,rows){
const ok=(s,m)=>{if(!s)throw Error(m)},p3=Array.from({length:13},(_,i)=>3**i),bit=(x,i)=>(x>>i)&1,pc=x=>{let c=0;for(;x;x>>>=1)c+=x&1;return c};
const id=(k,i=-1,s=-1,p=0)=>[k,i,s,p].join(':'),I=id('I'),K=id('K'),parse=s=>{let [k,i,j,p]=s.split(':');return {k,i:+i,s:+j,p:+p}};
const edges=L=>{let a=[];for(let i=0;i<L;i++){a.push([i,i+L]);if(i+1<L)a.push([i,i+1],[i+L,i+L+1])}return a};
const seams=[[4,0],[0,5],[9,6],[5,11]],comp=[[[1,I,I]],[[1,K,I],[1,I,K]],[],[]];
for(let [a,b] of seams)for(let s=0;s<2;s++){comp[2].push([-4,id('cr',a,s,1),id('an',b,s)],[4,id('an',a,s,1),id('cr',b,s)]);comp[3].push([-1,id('n',a,s),id('n',b,1-s)],[1,id('flip',a,s),id('flip',b,1-s)])}
const h=comp.slice(1).flat(),O=comp.flatMap(r=>r),first=[1,2].map(t=>[...new Set(O.map(r=>r[t]))]),delta=s=>{let o=parse(s);return ['an','cr','flip'].includes(o.k)?[o.k==='cr'?+(o.s===0):o.k==='an'?-(o.s===0):o.s===0?1:-1,o.k==='cr'?+(o.s===1):o.k==='an'?-(o.s===1):o.s===1?1:-1]:[0,0]};
const compat=(a,b,c)=>{let x=delta(a),y=delta(b),z=delta(c);return x.every((v,i)=>v===y[i]+z[i])};
let cells=[new Set,new Set],global={};for(let [name,B] of [['G',[[1,I,I]]],['H',h]]){let n=0;for(let a of O)for(let b of B)for(let c of O)if(compat(a[1],b[1],c[1])&&compat(a[2],b[2],c[2])){n++;for(let t=0;t<2;t++)cells[t].add([a[t+1],b[t+1],c[t+1]].join('|'))}global[name]=n;}
ok(JSON.stringify(global)===JSON.stringify(raw.global),'global');
function adj(s){let a=parse(s);if(a.k==='flip')return[id(a.k,a.i,1-a.s,a.p),1];if(a.k==='an'||a.k==='cr')return[id(a.k==='an'?'cr':'an',a.i,a.s,a.p),a.p?-1:1];return[s,1]}
function mapOp(s,j,d){let o=parse(s),sign=o.p&&d?-1:1;if(['cr','an'].includes(o.k)&&j<o.i&&d)sign=-sign;if(j!==o.i)return [d,sign];
 if(o.k==='n')return d===o.s+1?[d,sign]:null;
 if(o.k==='flip')return d===2-o.s?[o.s+1,sign]:null;
 if(o.k==='cr')return d===0?[o.s+1,sign]:null;
 if(o.k==='an')return d===o.s+1?[0,sign]:null;
 return[d,sign]}
function canon(key,n){let [a,b,c]=key.split('|');if([a,b,c].includes(K)){let [d,s]=adj(b),r=[c,d,a].join('|');return r<key?['K'+r,s]:['K'+key,1]}
let sig=[],sign=1;let [aa,ss]=adj(a);sign*=ss;
for(let i=0;i<n;i++){let ar=[];for(let d=0;d<3;d++){let x=mapOp(c,i,d),y=x&&mapOp(b,i,x[0]),z=y&&mapOp(aa,i,y[0]);ar.push(z?(z[0]+1)*x[1]*y[1]*z[1]:0)}
let k=ar.find(v=>v);if(!k)return[null,0];let g=k<0?-1:1;sign*=g;sig.push(ar.map(x=>x*g).join(','))}
return[sig.join(';'),sign]}
const choose=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return k<0||k>n?0:Math.round(v)};
function act(s,w,n,es,emit){let a=parse(s),d=i=>Math.floor(w/p3[i])%3;if(a.k==='I'){emit(w,1);return}if(a.k==='K'){let ds=Array.from({length:n},(_,i)=>d(i));for(let [i,j] of es){let x=ds[i],y=ds[j];if(x&&y){if(x!==y){emit(w,-1);emit(w+(y-x)*p3[i]+(x-y)*p3[j],1)}}else if(x||y){let between=0;for(let k=i+1;k<j;k++)between+=+(ds[k]!==0);emit(w+(y-x)*p3[i]+(x-y)*p3[j],between%2?4:-4)}}return}
let x=d(a.i);if(a.k==='n'){if(x===a.s+1)emit(w,1);return}if(a.k==='flip'){if(x===2-a.s)emit(w+(a.s+1-x)*p3[a.i],1);return}
if(a.k==='cr'?x!==0:x!==a.s+1)return;
let prior=0;
let all=0;for(let i=0;i<n;i++)if(d(i)){all++;if(i<a.i)prior++}
emit(w+(a.k==='cr'?a.s+1:-x)*p3[a.i],(prior+(a.p?all:0))%2?-1:1);
}
const add=(m,k,v)=>{let x=(m.get(k)||0n)+v;if(x)m.set(k,x);else m.delete(k)};
const bank=[],stats=[],checks=[];let scoreVisits=0;
for(let t=0;t<2;t++){let tr=t?trial.b:trial.a,n=tr.L*2,es=edges(tr.L),q=new Map,allw=[],idx=0;
for(let hole=0;hole<n;hole++)for(let k=0;k<2**(n-1);k++)if(pc(k)===tr.L-1){let w=0,j=0;for(let i=0;i<n;i++)if(i!==hole){w+=(1+(bit(k,j++)^t))*p3[i]};allw.push(w);let v=BigInt(tr.q[idx++]);if(v)q.set(w,v)}
ok(idx===tr.q.length,'q len');let sr=raw.rows[t],sm=merged.rows[t],rd=sm.reduction;
ok(cells[t].size===sr.demand.length&&sr.demand.every(x=>cells[t].has(x)),'all demands');
let classes=new Map,cc=new Map,zero=0;for(let key of cells[t]){let [sig,s]=canon(key,n);cc.set(key,[sig,s]);if(sig===null){zero++;continue}if(!classes.has(sig))classes.set(sig,[]);classes.get(sig).push(key)}
ok(classes.size===sm.cells&&zero===sm.zeros,'canonical census');let repSet=new Set(rd.reps.map(r=>r.key));ok(repSet.size===classes.size,'rep count');
for(let [key,rep,s] of rd.map){let [sig,z]=cc.get(key);if(!s)ok(sig===null&&rep===null,'zero');else{let [sig2,z2]=cc.get(rep);ok(sig===sig2&&s===z*z2&&repSet.has(rep),'merge '+key)}}
let V=new Map,S=new Map,fl=0;for(let a of first[t]){let m=new Map,ss=new Set;for(let w of allw)act(a,w,n,es,(v,c)=>{fl++;ss.add(v);if(q.has(w)){scoreVisits++;add(m,v,q.get(w)*BigInt(c))}});V.set(a,m);S.set(a,ss)}
ok(fl===sr.firstLegal,'first visits');
let maxSector=0;for(let [a,sector,count,dim] of sr.sectors){let du=delta(a),u=tr.L-(t?1:0)+du[0],d=tr.L-(t?0:1)+du[1];ok(sector[0]===u&&sector[1]===d&&S.get(a).size===count&&choose(n,u)*choose(n-u,d)===dim,'sector');maxSector=Math.max(maxSector,dim)}
function groups(keys){let m=new Map;for(let key of keys){let [a,b,c]=key.split('|'),k=b+'|'+c;if(!m.has(k))m.set(k,[]);m.get(k).push([a,b,c,key])}return m}
let rg=groups(cells[t]),mg=groups(repSet);ok(rg.size===sr.actionWords&&mg.size===sm.actionWords,'groups');
function struct(gr){let ac=0,dv=0;for(let list of gr.values()){let [,b,c]=list[0],set=new Set;for(let w of S.get(c))act(b,w,n,es,(v,z)=>{ac++;set.add(v)});for(let [a] of list)dv+=Math.min(S.get(a).size,set.size)}return[ac,dv]}
let [ar,dr]=struct(rg),[am,dm]=struct(mg);ok(ar===sr.actionLegal&&dr===sr.dotVisits&&am===sm.actionLegal&&dm===sm.dotVisits,'struct counts');
let vals=new Map;for(let list of mg.values()){let [,b,c]=list[0],v=new Map;for(let [w,x] of V.get(c))act(b,w,n,es,(y,k)=>{scoreVisits++;add(v,y,x*BigInt(k))});for(let [a,,,key] of list){let u=V.get(a),z=0n;scoreVisits+=Math.min(u.size,v.size);for(let [w,x] of u)z+=x*(v.get(w)||0n);vals.set(key,z)}}
let all=new Map(rd.map.map(([key,rep,s])=>[key,s?BigInt(s)*vals.get(rep):0n]));for(let [key,v] of rows.bank[t].allCells)ok(all.get(key)===BigInt(v),'cell mismatch '+key);
let N=0n,H4=0n,up=Array(n).fill(0n),dn=Array(n).fill(0n);for(let [w,x] of q){let z=x*x;N+=z;H4+=x*(V.get(K).get(w)||0n);for(let i=0;i<n;i++){let d=Math.floor(w/p3[i])%3;if(d===1)up[i]+=z;if(d===2)dn[i]+=z}}
ok(N===BigInt(tr.den)&&H4===BigInt(tr.num),'old norm/H');for(let i=0;i<n;i++)ok(up[i]===BigInt((t?tr.dn:tr.up)[i])&&dn[i]===BigInt((t?tr.up:tr.dn)[i]),'occupation');
stats.push({n,first:first[t].length,rawCells:cells[t].size,zero,mergedCells:classes.size,rawGroups:rg.size,mergedGroups:mg.size,firstLegal:fl,rawAction:ar,rawDot:dr,mergedAction:am,mergedDot:dm,maxSector});bank.push(all);checks.push({N:String(N),H4:String(H4),up:up.map(String),dn:dn.map(String)});
}
function form(a,b,mid){let z=0n;for(let x of a)for(let y of mid)for(let w of b)if(compat(x[1],y[1],w[1])&&compat(x[2],y[2],w[2]))z+=BigInt(x[0]*y[0]*w[0])*bank[0].get([x[1],y[1],w[1]].join('|'))*bank[1].get([x[2],y[2],w[2]].join('|'));return z}
let G=comp.map(a=>comp.map(b=>form(a,b,[[1,I,I]]))),H=comp.map(a=>comp.map(b=>form(a,b,h)));
for(let i=0;i<4;i++)for(let j=0;j<4;j++){ok(G[i][j]===BigInt(rows.G[i][j])&&H[i][j]===BigInt(rows.H4[i][j]),'full matrix');ok(G[i][j]===G[j][i]&&H[i][j]===H[j][i],'symmetry')}
ok(G[0][0]*4n===BigInt(trial.product.den)&&H[0][0]===BigInt(trial.product.num),'prior product');for(let i=0;i<4;i++)ok(H[i][0]===G[i][1]+G[i][2]+G[i][3],'HA');
const dot=(M,a,b)=>a.reduce((z,x,i)=>z+x*b.reduce((u,y,j)=>u+M[i][j]*y,0n),0n),det=M=>{if(!M.length)return 1n;return M[0].reduce((z,x,i)=>z+BigInt(i%2?-1:1)*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)};
let Q=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),ray={};
for(let name of ['structured','matched','ordinary']){let r=rows[name],cs=r.cols.map(v=>v.map(BigInt)),q=r.q.map(BigInt),g=cs.map(a=>cs.map(b=>dot(G,a,b))),h=cs.map(a=>cs.map(b=>dot(H,a,b)));for(let i=0;i<q.length;i++){ok(det(g.slice(0,i+1).map(v=>v.slice(0,i+1)))===BigInt(r.minors[i])&&BigInt(r.minors[i])>0n,'SPD');for(let j=0;j<q.length;j++)ok(g[i][j]===BigInt(r.g[i][j])&&h[i][j]===BigInt(r.h4[i][j]),'span matrix')}
let den=dot(g,q,q),num=dot(h,q,q);ok(den===BigInt(r.N)&&num===BigInt(r.H4)&&den>0n,'ray');let ticks=[fl(num*Q,4n*den),ce(num*Q,4n*den)].map(String);ok(JSON.stringify(ticks)===JSON.stringify(r.ticks),'ticks');ray[name]={num:String(num),den:String(4n*den),ticks}}
ok(scoreVisits===rows.total,'actual scalar count');return {scoreVisits,stats,global,G:G.map(r=>r.map(String)),H4:H.map(r=>r.map(String)),checks,ray};
}
if(typeof module!=='undefined')module.exports=audit;
