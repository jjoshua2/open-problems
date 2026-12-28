function n42Census(max=28){let V=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)V.push([x,y]);const norm=v=>v[0]**2+v[1]**2, DP=Array.from({length:V.length+1},()=>Array(14).fill(Infinity));DP[V.length][0]=0;for(let i=V.length-1;i>=0;i--){DP[i][0]=0;for(let j=1;j<=13;j++)DP[i][j]=Math.min(DP[i+1][j],norm(V[i])+DP[i+1][j-1])}function subs(n,m){let out={};function dfs(i,left,k,A){if(!left){(out[k]??=[]).push(A.map(j=>V[j]));return}for(let j=i;j<=V.length-left;j++){let s=k+norm(V[j]);if(s+DP[j+1][left-1]<=m)dfs(j+1,left-1,s,[...A,j])}}dfs(0,n,0,[]);return out}let u0=DP[0][9],d0=DP[0][9],up=subs(9,max-d0),dn=subs(9,max-u0),groups=new Map,count={};for(let [u,A]of Object.entries(up))for(let [d,B]of Object.entries(dn)){let k=+u+ +d;if(k>max)continue;for(let x of A)for(let y of B){let m=[0,1].map(j=>x.reduce((s,v)=>s+v[j],0)+y.reduce((s,v)=>s+v[j],0)).join(',');if(!groups.has(m))groups.set(m,[]);groups.get(m).push({ds:[x,y],k});count[k]=(count[k]||0)+1}}let types={};for(let [m,A]of groups){let sh=m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');let z=types[sh]??={n:A.length,kmin:Math.min(...A.map(x=>x.k)),kmax:Math.max(...A.map(x=>x.k)),count:0,ks:{}};if(z.n!==A.length)throw Error('sym');z.count++;if(z.count===1)for(let x of A)z.ks[x.k]=(z.ks[x.k]||0)+1;}return {groups,summary:{u0,d0,up:Object.fromEntries(Object.entries(up).map(([k,v])=>[k,v.length])),dn:Object.fromEntries(Object.entries(dn).map(([k,v])=>[k,v.length])),count,sectors:groups.size,types}}}

function n26Peer(C,filter='all',R=6){
 const D=10n**12n,E=793102304374039n,k=34906585039886n,vl=1329807601338n,vu=1329807601339n,self=-46679417452635n,a=27925268031908n,b=12913830000000n,W=2*R+1,N=2*W*W;
 const F=(x,d)=>x/d-(x<0n&&x%d?1n:0n),U=(x,d)=>-F(-x,d),abs=x=>x<0n?-x:x,max=(x,y)=>x>y?x:y,min=(x,y)=>x<y?x:y,isqrt=x=>{if(x<2n)return x;let t=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let q=(t+x/t)/2n;if(q>=t)return t;t=q}};
 const orb=[],id=(p,s)=>2*((p[0]+R)*W+p[1]+R)+s,pack=x=>String.fromCharCode(...x);
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let s=0;s<2;s++)orb.push({p:[x,y],s,k:x*x+y*y,high:Math.max(Math.abs(x),Math.abs(y))>2});
 const dist=(i,j)=>(orb[i].p[0]-orb[j].p[0])**2+(orb[i].p[1]-orb[j].p[1])**2,pk=(i,j)=>[orb[i].p[0]+orb[j].p[0],orb[i].p[1]+orb[j].p[1],orb[i].s+orb[j].s].join(':');
 const pairGroups=new Map;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let p=pk(i,j),v=pairGroups.get(p)||[];v.push([i,j]);pairGroups.set(p,v)}
 const rad=new Map;function radical(d){if(!rad.has(d)){if(d<=0)throw Error('zero');let dd=BigInt(d),L=isqrt(vl*vl/dd),h=isqrt(vu*vu/dd);if(dd*h*h<vu*vu)h++;rad.set(d,[L,h])}return rad.get(d)}
 const outputsCache=new Map;function outputBucket(z){let h=orb[z.c].high?z.c:orb[z.d].high?z.d:-1;return h<0?0:1+((h*7+3)%19)}
function outputs(p,q){let key=p*N+q;if(outputsCache.has(key))return outputsCache.get(key);let hi=new Map,low=[],P=orb[p],Q=orb[q],mom=[P.p[0]+Q.p[0],P.p[1]+Q.p[1]],spin=P.s+Q.s;
for(let c=0;c<N;c++){let U=orb[c],sd=spin-U.s;if(sd<0||sd>1)continue;let v=[mom[0]-U.p[0],mom[1]-U.p[1]];if(v.some(x=>Math.abs(x)>R))continue;let d=id(v,sd);if(c>=d||c===p||c===q||d===p||d===q)continue;let V=orb[d],e=P.s===U.s&&Q.s===V.s?dist(p,c):0,f=P.s===V.s&&Q.s===U.s?dist(p,d):0;if(!e&&!f)throw Error("spin");if(e&&e===f)continue;let L=0n,H=0n;if(e){let [l,h]=radical(e);L+=l;H+=h}if(f){let [l,h]=radical(f);L-=h;H-=l}if(!L&&!H)continue;let z={c,d,L,H};if(U.high&&V.high)hi.set(c*N+d,z);else low.push(z)}
let buckets=Array.from({length:20},()=>[]);for(let z of low)buckets[outputBucket(z)].push(z);let r={hi,low,buckets};outputsCache.set(key,r);return r}
 const den=K=>a*BigInt(K)+b-E;
 const product=(x,y,d)=>{let p=[x.L*y.L,x.L*y.H,x.H*y.L,x.H*y.H];return[F(p.reduce(min),d),U(p.reduce(max),d)]};
 let kern=new Map;function kernel(x,y,Kmin){let i=x.p*N+x.q,j=y.p*N+y.q,ky=[x.sp,Math.min(i,j),Math.max(i,j),Kmin].join(':');if(x.sp!==y.sp||pk(x.p,x.q)!==pk(y.p,y.q))throw Error('core invariant');if(kern.has(ky))return kern.get(ky);let A=outputs(x.p,x.q).hi,B=outputs(y.p,y.q).hi,L=0n,H=0n,n=0;for(let [k,z]of A){let t=B.get(k);if(!t)continue;let kc=x.sp+orb[z.c].k+orb[z.d].k;if(kc<Kmin||den(kc)<=0n)throw Error('high Q');let [l,h]=product(z,t,den(kc));L+=l;H+=h;n++}let q={L,H,n};kern.set(ky,q);return q}
 let tailCache=new Map;function tail(K,c,d,Kmin){let ky=[K,c,d,Kmin].join(':');if(tailCache.has(ky))return tailCache.get(ky);let val=0n;for(let m=BigInt(R+1-c);m<=128n;m++){let D=den(Math.max(Kmin,K+Number(2n*m*m-BigInt(d)*m)));if(D<=0n||4n*m<BigInt(d))throw Error('tail');val+=U(8n*vu*vu,m*D)}if(den(BigInt(K)+2n*129n**2n-BigInt(d)*129n)<a*129n**2n||258n<BigInt(d))throw Error('integral');val+=U(4n*vu*vu,a*128n**2n);tailCache.set(ky,val);return val}
 let results=[];
 for(let [sh,t]of Object.entries(C.summary.types))if(filter==='all'||filter.includes(sh)){
 let arr=C.groups.get(sh).map(x=>({K:x.k,A:x.ds.flatMap((v,s)=>v.map(p=>id(p,s))).sort((a,b)=>b-a)})),n=arr.length,Kmin=t.kmin%2===0?30:29;
 if(den(Kmin)<=0n)throw Error('den');if(n>200)throw Error('resource cap');let parents=new Map(arr.map((x,i)=>[pack(x.A),i])),cores=new Map,kids=new Map,H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),diag=[],links=0,highLinks=0,inner=0,corePairs=0;
 for(let i=0;i<n;i++){let {K,A}=arr[i],occ=new Set(A),d=BigInt(K)*k+self;
 for(let j=0;j<18;j++)for(let l=j+1;l<18;l++){let p=A[l],q=A[j],u=orb[p],v=orb[q],sp=K-u.k-v.k,core=A.filter((_,i)=>i!==j&&i!==l),key=pack(core),sign=(l+j)%2?-1:1,c=Math.max(...u.p.map(Math.abs),...v.p.map(Math.abs)),d0=isqrt(4n*BigInt(dist(p,q)));if(d0*d0<4n*BigInt(dist(p,q)))d0++;
 if(u.p.some((x,i)=>Math.abs(x+v.p[i])>4)||c>2)throw Error('tail geom');
 let T=tail(K,c,Number(d0),Kmin),G=cores.get(key)||[];G.push({i,p,q,sp,sign,T});cores.set(key,G);if(u.s===v.s)d-=radical(dist(p,q))[1];
 highLinks+=outputs(p,q).hi.size;
 }diag.push(d)}
 let tailRow=Array(n).fill(0n);
 for(let G of cores.values()){
 for(let x of G)for(let y of G)tailRow[x.i]+=U(x.T+y.T,2n);
 for(let j=0;j<G.length;j++)for(let l=j;l<G.length;l++){let x=G[j],y=G[l],v=kernel(x,y,Kmin),sg=x.sign*y.sign,L=sg>0?v.L:-v.H,H=sg>0?v.H:-v.L;GL[x.i][y.i]+=L;GU[x.i][y.i]+=H;if(j!==l){GL[y.i][x.i]+=L;GU[y.i][x.i]+=H}corePairs++}}
 let childCount=0,peakKids=0,bucketCounts=[],occsets=arr.map(x=>new Set(x.A));
 for(let bucket=0;bucket<20;bucket++){kids.clear();let before=links;for(let [key,G]of cores){let core=Array.from(key,x=>x.charCodeAt(0));for(let {i,p,q,sp,sign}of G){let occ=occsets[i];for(let z of outputs(p,q).buckets[bucket]){let {c,d,L,H:U}=z;if(occ.has(c)||occ.has(d))continue;let child=core.slice(),sg=sign;for(let x of [d,c]){let at=child.findIndex(y=>y<x);if(at<0)at=child.length;if(at%2)sg=-sg;child.splice(at,0,x)}let less=x=>{let lo=0,hi=core.length;while(lo<hi){let m=(lo+hi)>>1;if(core[m]>x)lo=m+1;else hi=m}return core.length-lo};let sg2=(less(p)+less(q)+less(d)+less(c))%2?-1:1;if(sg!==sg2)throw Error("alternate CAR");if(sg<0)[L,U]=[-U,-L];let ky=pack(child),j2=parents.get(ky);if(j2!==undefined){if(bucket!==0||H[i][j2]!==null)throw Error('duplicate P');H[i][j2]=[L,U];inner++;continue}let kc=sp+orb[c].k+orb[d].k;if(kc<Kmin||den(kc)<=0n)throw Error('low Q');let x=kids.get(ky)||{kc,V:[]};if(x.kc!==kc||x.V.some(y=>y.i===i))throw Error('duplicate Q');x.V.push({i,L,H:U});kids.set(ky,x);links++}}}
 childCount+=kids.size;peakKids=Math.max(peakKids,kids.size);if(peakKids>1100000)throw Error('resource cap');bucketCounts.push([kids.size,links-before]);
 for(let {kc,V}of kids.values())for(let j=0;j<V.length;j++)for(let l=j;l<V.length;l++){let x=V[j],y=V[l],[L,H]=product(x,y,den(kc));GL[x.i][y.i]+=L;GU[x.i][y.i]+=H;if(j!==l){GL[y.i][x.i]+=L;GU[y.i][x.i]+=H}}

 }kids.clear();
 let M=Array.from({length:n},()=>Array(n).fill(0n)),rad=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i===j)M[i][i]=diag[i]-E-GU[i][i]-tailRow[i];else{let [l,h]=H[i][j]??[0n,0n],[l2,h2]=H[j][i]??[0n,0n];if(l!==l2||h!==h2||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error('Hermiticity');let lo=l-GU[i][j],hi=h-GL[i][j],mid=F(lo+hi,2n);M[i][j]=mid;rad[i]+=max(mid-lo,hi-mid);}
 for(let i=0;i<n;i++)M[i][i]-=rad[i];
 let gersh=M.map((v,i)=>v[i]-v.reduce((s,z,j)=>s+(i===j?0n:abs(z)),0n)),minG=gersh.reduce(min),piv=[],minRatio=null,q=Array(n).fill(1000000n),weighted=null,iterations=0;const row=i=>M[i][i]*q[i]-M[i].reduce((s,z,j)=>s+(i===j?0n:abs(z)*q[j]),0n);for(let it=0;it<100;it++){weighted=q.map((_,i)=>row(i)).reduce(min);if(weighted>0n)break;let change=0;for(let i=0;i<n;i++){let d=M[i][i];if(d<=0n)continue;let off=d*q[i]-row(i),v=U(off+1n,d);if(v>q[i]){q[i]=v;change++}}iterations++;if(!change||q.some(x=>x>10n**30n))break}weighted=q.map((_,i)=>row(i)).reduce(min);results.push({shape:sh,K0:t.kmin,Kmax:t.kmax,n,count:t.count,Kmin,links,highLinks,children:childCount,peakKids,bucketCounts,cores:cores.size,corePairs,inner,minG:String(minG),pivots:piv.length,minRatio:minRatio===null?null:String(minRatio),pass:weighted>0n,weighted:String(weighted),iterations,q:q.map(String),diag:diag.map(String),tailRow:tailRow.map(String),mat:M.map(r=>r.map(String)),gersh:gersh.map(String),piv})
 if(false)notify({shape:sh,n,K0:t.kmin,links,highLinks,children:childCount,peakKids,cores:cores.size,inner,minG:String(minG),pivots:piv.length})
 }
 return results
}


module.exports={n42Census,n26Peer};