
function tvSetup(w){
 const N=16,M=1<<N,pc=new Uint8Array(M);for(let i=1;i<M;i++)pc[i]=pc[i&(i-1)]+1;
 const bitmask=a=>a.reduce((s,x)=>s|(1<<x),0),diag=new Float64Array(M),edges=new Map,fwht=a=>{for(let d=1;d<M;d*=2)for(let i=0;i<M;i+=2*d)for(let j=i;j<i+d;j++){let u=a[j],v=a[j+d];a[j]=u+v;a[j+d]=u-v}return a};
 for(let [kind,h,z,c]of w.coeff){let k=bitmask(z);if(kind==="Z")diag[k]+=c;else{let [a,b]=h,ky=a+":"+b,e=edges.get(ky);if(!e){e={a,b,m:(1<<a)|(1<<b),between:((1<<b)-1)^((1<<(a+1))-1),v:new Float64Array(M)};edges.set(ky,e)}e.v[k]+=c}}
 fwht(diag);for(let e of edges.values())fwht(e.v);
 const words=Array.from({length:17},()=>[]);for(let x=0;x<M;x++)words[pc[x]].push(x);
 const actions={};for(let [name,f]of [["x",(x,y)=>[3-x,y]],["y",(x,y)=>[x,3-y]],["s",(x,y)=>[y,x]]]){
  let perm=Array.from({length:N},(_,i)=>{let [x,y]=f(i&3,i>>2);return x+4*y}),dest=new Uint16Array(M),sg=new Int8Array(M);sg[0]=1;
  for(let x=1;x<M;x++){let low=x&-x,i=31-Math.clz32(low),r=x^low,d=dest[r];dest[x]=d|(1<<perm[i]);sg[x]=sg[r]*(pc[d&((1<<perm[i])-1)]&1?-1:1)}actions[name]={dest,sg}}
 const dest=new Uint16Array(M),sg=new Int8Array(M);for(let i=0;i<M;i++){dest[i]=i^65535;sg[i]=pc[i&0xf0f0]&1?-1:1}actions.p={dest,sg};
 function fullrow(x){let r=[[x,diag[x]]];for(let e of edges.values()){if(Boolean(x&(1<<e.a))===Boolean(x&(1<<e.b)))continue;let s=pc[x&e.between]&1?1:-1,h=s*e.v[x];if(h)r.push([x^e.m,h])}return r}
 let sym=0;for(let [name,{dest,sg}]of Object.entries(actions)){for(let x=0;x<M;x++){let y=dest[x];if(dest[y]!==x||sg[x]*sg[y]!==1||diag[x]!==diag[y])throw Error('sym diag '+name);let row=new Map(fullrow(y));for(let [z,h]of fullrow(x)){if(row.get(dest[z])!==h*sg[x]*sg[z])throw Error('sym CAR '+name+' '+x);sym++}}}
 function block(n,chars){let gen=Object.entries(chars).map(([g,s])=>[actions[g],s]),seen=new Uint8Array(M),ix=new Int32Array(M).fill(-1),sg=new Int8Array(M),rep=[],sizes=[];
 for(let x of words[n]){if(seen[x])continue;let q=[x],ph=new Map([[x,1]]),bad=false;for(let i=0;i<q.length;i++){let t=q[i];for(let [g,s]of gen){let y=g.dest[t],z=ph.get(t)*g.sg[t]*s;if(ph.has(y)){if(ph.get(y)!==z)bad=true}else{ph.set(y,z);q.push(y)}}}for(let t of q)seen[t]=1;if(bad)continue;let i=rep.length;rep.push(x);sizes.push(q.length);for(let [t,s]of ph){ix[t]=i;sg[t]=s}}
 let R=[];for(let i=0;i<rep.length;i++){let row=new Map;for(let [y,h]of fullrow(rep[i])){let j=ix[y];if(j>=0)row.set(j,(row.get(j)??0)+h*sg[y])}R.push(row)}for(let i=0;i<R.length;i++)for(let [j,v]of R[i])if(v*sizes[i]!==((R[j].get(i)??0)*sizes[j]))throw Error('weighted H');
 return {n,chars,rep,sizes,ix,sg,R};
 }
 return {pc,diag,edges,words,actions,fullrow,block,sym}
}
function lowLanczos(b,threshold,m=128,nretain=16){
 let n=b.rep.length;if(!n)return[];let rows=b.R.map((r,i)=>Array.from(r).map(([j,v])=>[j,v*Math.sqrt(b.sizes[i]/b.sizes[j])/1e6])),dot=(a,c)=>{let z=0;for(let i=0;i<n;i++)z+=a[i]*c[i];return z},mv=(x,y)=>{for(let i=0;i<n;i++){let z=0;for(let [j,v]of rows[i])z+=v*x[j];y[i]=z}},norm=x=>Math.sqrt(dot(x,x));
 let q=Float64Array.from(b.rep,(_,i)=>Math.sin((i+1)*.81239)+Math.cos((i+1)*1.3719)),z=norm(q);for(let i=0;i<n;i++)q[i]/=z;let Q=[],alpha=[],beta=[],y=new Float64Array(n);
 for(let k=0;k<Math.min(n,m);k++){Q.push(q);mv(q,y);alpha.push(dot(q,y));for(let t=0;t<2;t++)for(let u of Q){let a=dot(u,y);for(let i=0;i<n;i++)y[i]-=a*u[i]}let z=norm(y);if(k===Math.min(n,m)-1||z<1e-13)break;beta.push(z);q=Float64Array.from(y,v=>v/z)}
 let t=alpha.slice(),e=beta.concat([0]),a=t.length,V=Array.from({length:a},(_,i)=>Float64Array.from({length:a},(_,j)=>+(i===j)));
 for(let l=0;l<a;l++){let it=0;for(;;){let h=l;for(;h<a-1;h++)if(Math.abs(e[h])<=1e-14*(Math.abs(t[h])+Math.abs(t[h+1])+1))break;if(h===l)break;if(++it>200)throw Error('QL');let g=(t[l+1]-t[l])/(2*e[l]),r=Math.hypot(g,1);g=t[h]-t[l]+e[l]/(g+(g>=0?r:-r));let s=1,c=1,p=0,i;
 for(i=h-1;i>=l;i--){let f=s*e[i],b=c*e[i];r=Math.hypot(f,g);e[i+1]=r;if(r===0){t[i+1]-=p;e[h]=0;break}s=f/r;c=g/r;g=t[i+1]-p;r=(t[i]-g)*s+2*c*b;p=s*r;t[i+1]=g+p;g=c*r-b;for(let k=0;k<a;k++){let x=V[k][i+1];V[k][i+1]=s*V[k][i]+c*x;V[k][i]=c*V[k][i]-s*x}}
 if(r===0&&i>=l)continue;t[l]-=p;e[l]=g;e[h]=0}}
 let ids=Array.from({length:a},(_,i)=>i).sort((i,j)=>t[i]-t[j]).slice(0,nretain);return ids.map(j=>{let u=new Float64Array(n);for(let k=0;k<a;k++)for(let i=0;i<n;i++)u[i]+=Q[k][i]*V[k][j];mv(u,y);let E=dot(u,y),res=0;for(let i=0;i<n;i++)res+=(y[i]-E*u[i])**2;let ret={E:E*1e6,res:Math.sqrt(res)*1e6};if(ret.E<threshold){let q=new Float64Array(65536);for(let x=0;x<q.length;x++)if(b.ix[x]>=0)q[x]=b.sg[x]*u[b.ix[x]]/Math.sqrt(b.sizes[b.ix[x]]);ret.q=q}return ret});
}
function screenTV(w,threshold=-6068912){let s=tvSetup(w),states=[],blocks=[];for(let n=5;n<=8;n++){for(let x of [-1,1])for(let y of [-1,1]){if(x===1&&y===-1)continue;for(let z of x===y?[-1,1]:[0])for(let p of n===8?[-1,1]:[0]){let chars={x,y};if(z)chars.s=z;if(p)chars.p=p;let b=s.block(n,chars),lc=lowLanczos(b,threshold,170,28);blocks.push({n,chars,dim:b.rep.length,vals:lc.map(v=>({E:v.E,res:v.res}))});for(let [i,v]of lc.entries())if(v.q){states.push({n,chars,i,...v});if(x!==y){let q2=new Float64Array(65536),a=s.actions.s;for(let m of s.words[n])q2[a.dest[m]]=a.sg[m]*v.q[m];states.push({n,chars:{...chars,x:y,y:x},i,E:v.E,res:v.res,q:q2})}}} }if(typeof notify==='function')notify({n,blocks:blocks.filter(z=>z.n===n).length,states:states.length})}
 for(let a of [...states])if(a.n<8){let q=new Float64Array(65536),g=s.actions.p;for(let m of s.words[a.n])q[g.dest[m]]=g.sg[m]*a.q[m];states.push({n:16-a.n,chars:{...a.chars,PH:true},i:a.i,E:a.E,res:a.res,q})}
 return {sym:s.sym,blocks,states,pc:s.pc}
}
function jointScreen(S,deltaGrid,B=-6268912){
 let {states,pc}=S,result=[];
 for(let n=7;n<=10;n++){
 let cols=[];for(let t=0;t<16;t++)for(let [i,a]of states.entries())if(a.n===n-pc[t])cols.push({t,i,a});
 let N=cols.length,cross=Array.from({length:N},()=>new Float64Array(N));for(let i=0;i<N;i++){let l=cols[i];for(let j=0;j<N;j++){let r=cols[j],z=0;for(let m=0;m<4096;m++)z+=l.a.q[r.t+(m<<4)]*r.a.q[m+(l.t<<12)];cross[i][j]=z}}
 for(let d of deltaGrid){let C=cols.map((c,i)=>({i,w:Math.max(0,B+d-c.a.E)})).filter(c=>c.w>0),k=C.length,M=2*k;if(!k){result.push({n,d,cols:0,reserve:2*d});continue}
 let A=Array.from({length:M},()=>new Float64Array(M));for(let i=0;i<k;i++){A[i][i]=A[k+i][k+i]=C[i].w;for(let j=0;j<k;j++){let v=Math.sqrt(C[i].w*C[j].w)*cross[C[i].i][C[j].i];A[i][k+j]=A[k+j][i]=v}}
 let x=Float64Array.from({length:M},(_,i)=>Math.sin(i*1.238+1)+Math.cos(i*.438)),y=new Float64Array(M),e=0,res=0;for(let it=0;it<300;it++){let z=0;for(let i=0;i<M;i++){let v=0;for(let j=0;j<M;j++)v+=A[i][j]*x[j];y[i]=v;z+=v*v}z=Math.sqrt(z);for(let i=0;i<M;i++)x[i]=y[i]/z}
 for(let i=0;i<M;i++){let v=0;for(let j=0;j<M;j++)v+=A[i][j]*x[j];y[i]=v;e+=v*x[i]}for(let i=0;i<M;i++)res+=(y[i]-e*x[i])**2;result.push({n,d,cols:k,lambda:e,res:Math.sqrt(res),reserve:2*d-e})
 }if(typeof notify==='function')notify({n,rows:result.filter(r=>r.n===n)})}
 return result;
}

function jointFast(S,deltaGrid,ns=[10],B=-6268912){
 const {states,pc}=S,mid=Array.from({length:13},()=>[]);for(let m=0;m<4096;m++)mid[pc[m]].push(m);
 let result=[];
 for(let n of ns){
 let cols=[];for(let t=0;t<16;t++)for(let [i,a]of states.entries())if(a.n===n-pc[t])cols.push({t,i,a});
 let N=cols.length,cross=Array.from({length:N},()=>new Float64Array(N));for(let i=0;i<N;i++){let l=cols[i],a=l.a.q,t=l.t<<12;for(let j=0;j<N;j++){let r=cols[j],b=r.a.q,h=r.t,k=n-pc[l.t]-pc[r.t],z=0;if(k>=0&&k<=12)for(let m of mid[k])z+=a[h+(m<<4)]*b[m+t];cross[i][j]=z}}
 for(let d of deltaGrid){let C=cols.map((c,i)=>({i,w:Math.max(0,B+d-c.a.E)})).filter(c=>c.w>0),k=C.length,M=2*k;
 if(!k){result.push({n,d,cols:0,reserve:2*d});continue}
 let A=Array.from({length:k},()=>new Float64Array(k)),w=Float64Array.from(C,c=>c.w);for(let i=0;i<k;i++)for(let j=0;j<k;j++)A[i][j]=Math.sqrt(w[i]*w[j])*cross[C[i].i][C[j].i];
 let best=null;
 for(let start=0;start<2;start++){let x=Float64Array.from({length:M},(_,i)=>Math.sin(i*(1.238+.117*start)+1)+Math.cos(i*(.438+.089*start))),y=new Float64Array(M);
 function mv(){for(let i=0;i<k;i++){y[i]=w[i]*x[i];y[k+i]=w[i]*x[k+i]}for(let i=0;i<k;i++){let a=A[i],xi=x[i],v=0;for(let j=0;j<k;j++){v+=a[j]*x[k+j];y[k+j]+=a[j]*xi}y[i]+=v}}
 for(let it=0;it<350;it++){mv();let z=0;for(let i=0;i<M;i++)z+=y[i]*y[i];z=Math.sqrt(z);for(let i=0;i<M;i++)x[i]=y[i]/z}
 mv();let e=0,res=0;for(let i=0;i<M;i++)e+=y[i]*x[i];for(let i=0;i<M;i++)res+=(y[i]-e*x[i])**2;let r={n,d,cols:k,lambda:e,res:Math.sqrt(res),reserve:2*d-e,start};if(!best||e>best.lambda)best=r}
 result.push(best);if(typeof notify==='function')notify(best)
 }}
 return result;
}
