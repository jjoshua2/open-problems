
function runProfile(w,W){
 let s=overlapSetup(),ts=tvSetup(w),old=s.all(W),new8=[],rows=[],B=-6268912,Bn=w.B;
 function phase(a){let g=s.actions.y,p=0;for(let x of s.words[a.n])if(a.q[x]){let q=a.q[g.dest[x]]*g.sg[x]/a.q[x];if(q!==1&&q!==-1)throw Error("reflection");if(p&&p!==q)throw Error("phase");p=q}return {...a,yphase:p}}

 function copy(v,gname){let g=s.actions[gname],q=new Float64Array(65536);for(let m of s.words[v.n])q[g.dest[m]]=g.sg[m]*v.q[m];return{...v,n:gname==='p'?16-v.n:v.n,chars:gname==='s'?{...v.chars,x:v.chars.y,y:v.chars.x}:v.chars,q}}
 for(let z of W.filter(a=>a.n>=6)){let b=ts.block(z.n,z.chars),m=b.rep.length>2000?300:230,lc=lowLanczos(b,B+400000,m,32);rows.push({i:z.i,n:z.n,chars:z.chars,vals:lc.map(({E,res})=>({E,res}))});for(let a of lc.filter(a=>a.q)){let v={n:z.n,chars:z.chars,i:z.i,...a},vs=[v];if(z.chars.x!==z.chars.y)vs.push(copy(v,'s'));for(let v of vs){new8.push(v);if(z.n<8)new8.push(copy(v,'p'))}}notify({i:z.i,n:z.n,selected:lc.filter(a=>a.q).length,maxRes:Math.max(0,...lc.filter(a=>a.q).map(a=>a.res)),next:lc.find(a=>!a.q)?.E})}
 function gramProfile(states,n,d,T){
 states=states.map(phase);let cols=[];for(let t=0;t<16;t++)for(let [i,a]of states.entries())if(a.n===n-s.pc[t])cols.push({t,i,a,phase:a.yphase*((s.pc[t]*(n-s.pc[t]))%2?-1:1)});let k=cols.length,S=2**36;
 let f=r=>Math.max(Bn[Math.min(r,16-r)]??-Infinity,B+d[Math.min(r,16-r)]),D=Array.from({length:5},(_,h)=>Array.from({length:5},(_,t)=>f(n-h)+f(n-t)-2*B-T));
 let A=Array.from({length:k},()=>new Float64Array(k)),C=Array.from({length:k},()=>new Float64Array(k)),cache=new Map,pc=s.pc;let maxSym=0,maxR=0;
 for(let i=0;i<k;i++){let l=cols[i],t=pc[l.t];for(let j=0;j<=i;j++){let r=cols[j];if(l.t!==r.t)continue;let key=l.i+','+r.i+','+t,z=cache.get(key);if(z===undefined){let q=l.a.q,p=r.a.q,v=0,vr=0,div=D.map(a=>1/a[t]);for(let x of s.words[l.a.n]){let y=q[x]*p[x];v+=y*div[pc[x&15]];vr+=y*div[pc[x>>12]]}z=v/S;cache.set(key,z);maxR=Math.max(maxR,Math.abs(z-vr*l.phase*r.phase/S))}A[i][j]=A[j][i]=z}for(let j=0;j<k;j++){let r=cols[j],h=pc[r.t],m=n-t-h;if(m<0||m>12)continue;let z=0,q=l.a.q,p=r.a.q,rt=r.t,lt=l.t<<12;for(let u of s.overlap[m])z+=q[rt+(u<<4)]*p[u+lt];C[i][j]=z*r.phase/(D[h][t]*S)}}
 for(let i=0;i<k;i++)for(let j=0;j<i;j++)maxSym=Math.max(maxSym,Math.abs(C[i][j]-C[j][i]));if(!Number.isFinite(maxSym)||!Number.isFinite(maxR)||maxSym>1e-10||maxR>1e-10)throw Error("sym "+maxSym+" "+maxR);
 let results=[];for(let sign of [-1,1]){let L=Array.from({length:k},()=>new Float64Array(k)),min=Infinity,fail=null;for(let i=0;i<k&&!fail;i++)for(let j=0;j<=i;j++){let z=(i===j?1:0)-A[i][j]-sign*C[i][j];let u=L[i],v=L[j];for(let h=0;h<j;h++)z-=u[h]*v[h];if(i===j){min=Math.min(min,z);if(!(z>0)){fail={i,z};break}u[i]=Math.sqrt(z)}else u[j]=z/v[j]}results.push({sign,min,pass:!fail,fail})}
 return {n,T,d:d.slice(5,9),k,maxSym,maxR,results,pass:results.every(r=>r.pass)}
 }

 let out=[],profiles=[[150000,250000,300000,300000],[150000,300000,300000,300000],[150000,300000,350000,350000],[150000,350000,350000,400000],[150000,400000,400000,400000],[150000,250000,400000,400000]];
 for(let ds of profiles){let d=[0,0,0,0,0,...ds],bad=[];for(let r of rows){let cut=B+d[r.n],sel=r.vals.filter(v=>v.E<cut),next=r.vals.find(v=>v.E>=cut);let maxRes=Math.max(0,...sel.map(v=>v.res));if(maxRes>1||!next||next.E-cut<Math.max(120,2*next.res))bad.push({i:r.i,n:r.n,maxRes,next,cut})}notify({profile:ds,bad});if(bad.length){out.push({profile:ds,bad,pass:false,reason:"residual coverage"});continue}
 let states=old.filter(a=>Math.min(a.n,16-a.n)===5).concat(new8.filter(a=>a.E<B+d[Math.min(a.n,16-a.n)]).map(a=>({...a,q:Float64Array.from(a.q,x=>Math.round(2**18*Math.sqrt(B+d[Math.min(a.n,16-a.n)]-a.E+120)*x))})));
 let r=gramProfile(states,10,d,18000);out.push(r);notify(r);if(!r.pass){let r=gramProfile(states,10,d,16000);out.push(r);notify(r)}else{for(let n=6;n<=9;n++){let r=gramProfile(states,n,d,18000);out.push(r);notify(r)}}}
 return {rows,out,profiles}
}
