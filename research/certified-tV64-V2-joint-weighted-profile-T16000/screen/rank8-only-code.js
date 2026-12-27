
function runProfile(w,W){
 let s=overlapSetup(),ts=tvSetup(w),old=s.all(W),new8=[],rows=[],B=-6268912,Bn=w.B;
 function phase(a){let g=s.actions.y,p=0;for(let x of s.words[a.n])if(a.q[x]){let q=a.q[g.dest[x]]*g.sg[x]/a.q[x];if(q!==1&&q!==-1)throw Error("reflection");if(p&&p!==q)throw Error("phase");p=q}return {...a,yphase:p}}
 for(let z of W.filter(a=>a.n===8)){let b=ts.block(z.n,z.chars),lc=lowLanczos(b,B+350000,200,24);rows.push({i:z.i,chars:z.chars,vals:lc.map(({E,res})=>({E,res}))});for(let a of lc.filter(a=>a.q)){let v={n:8,chars:z.chars,i:z.i,...a};new8.push(v);if(z.chars.x!==z.chars.y)new8.push(s.copy?s.copy(v,'s'):(()=>{let q=new Float64Array(65536),g=s.actions.s;for(let m of s.words[8])q[g.dest[m]]=g.sg[m]*v.q[m];return{...v,chars:{...v.chars,x:v.chars.y,y:v.chars.x},q}})())}notify({i:z.i,selected:lc.filter(a=>a.q).length})}
 function gramProfile(states,n,d,T){
 states=states.map(phase);let cols=[];for(let t=0;t<16;t++)for(let [i,a]of states.entries())if(a.n===n-s.pc[t])cols.push({t,i,a,phase:a.yphase*((s.pc[t]*(n-s.pc[t]))%2?-1:1)});let k=cols.length,S=2**36;
 let f=r=>Math.max(Bn[Math.min(r,16-r)]??-Infinity,B+d[Math.min(r,16-r)]),D=Array.from({length:5},(_,h)=>Array.from({length:5},(_,t)=>f(n-h)+f(n-t)-2*B-T));
 let A=Array.from({length:k},()=>new Float64Array(k)),C=Array.from({length:k},()=>new Float64Array(k)),cache=new Map,pc=s.pc;let maxSym=0,maxR=0;
 for(let i=0;i<k;i++){let l=cols[i],t=pc[l.t];for(let j=0;j<=i;j++){let r=cols[j];if(l.t!==r.t)continue;let key=l.i+','+r.i+','+t,z=cache.get(key);if(z===undefined){let q=l.a.q,p=r.a.q,v=0,vr=0,div=D.map(a=>1/a[t]);for(let x of s.words[l.a.n]){let y=q[x]*p[x];v+=y*div[pc[x&15]];vr+=y*div[pc[x>>12]]}z=v/S;cache.set(key,z);maxR=Math.max(maxR,Math.abs(z-vr*l.phase*r.phase/S))}A[i][j]=A[j][i]=z}for(let j=0;j<k;j++){let r=cols[j],h=pc[r.t],m=n-t-h;if(m<0||m>12)continue;let z=0,q=l.a.q,p=r.a.q,rt=r.t,lt=l.t<<12;for(let u of s.overlap[m])z+=q[rt+(u<<4)]*p[u+lt];C[i][j]=z*r.phase/(D[h][t]*S)}}
 for(let i=0;i<k;i++)for(let j=0;j<i;j++)maxSym=Math.max(maxSym,Math.abs(C[i][j]-C[j][i]));if(!Number.isFinite(maxSym)||!Number.isFinite(maxR)||maxSym>1e-10||maxR>1e-10)throw Error("sym "+maxSym+" "+maxR);
 let results=[];for(let sign of [-1,1]){let L=Array.from({length:k},()=>new Float64Array(k)),min=Infinity,fail=null;for(let i=0;i<k&&!fail;i++)for(let j=0;j<=i;j++){let z=(i===j?1:0)-A[i][j]-sign*C[i][j];let u=L[i],v=L[j];for(let h=0;h<j;h++)z-=u[h]*v[h];if(i===j){min=Math.min(min,z);if(!(z>0)){fail={i,z};break}u[i]=Math.sqrt(z)}else u[j]=z/v[j]}results.push({sign,min,pass:!fail,fail})}
 return {n,T,d:d[8],k,maxSym,maxR,results,pass:results.every(r=>r.pass)}
 }
 let out=[];for(let delta of [150000,200000,250000,300000,350000]){let d=[0,0,0,0,0,150000,150000,150000,delta],states=delta===150000?old:old.filter(a=>a.n!==8).concat(new8.filter(a=>a.E<B+delta).map(a=>({...a,q:Float64Array.from(a.q,x=>Math.round(2**18*Math.sqrt(B+delta-a.E+120)*x))})));
 let r=gramProfile(states,10,d,18000);out.push(r);notify(r);if(!r.pass){let r=gramProfile(states,10,d,16000);out.push(r);notify(r)}else{for(let n=6;n<=9;n++){let r=gramProfile(states,n,d,18000);out.push(r);notify(r)}}
 }return {rows,out}
}
