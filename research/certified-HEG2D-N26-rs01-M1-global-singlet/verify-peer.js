// Node standalone exact independent replay. Usage node verify-peer.js even|highodd|mixed|all
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const read=n=>fs.readFileSync(path.join(__dirname,n)),json=n=>JSON.parse(read(n)),blobSha=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const anc=json('anchors.json');for(let x of anc.sources){let raw=read(x.file);assert.equal(blobSha(raw),x.sha);let z=JSON.parse(raw);assert.equal(z.model,'HEG2D');assert.equal(z.lattice,'square');assert.equal(z.n_sites,26);assert.equal(z.boundary,'P');assert.equal(z.params.N_up,13);assert.equal(z.params.N_dn,13);assert.equal(z.params.twist,'Gamma')}

function n26Constants(){const S=10n**12n,P=10n**60n,C=(a,b)=>(a+b-1n)/b;function atan(d){let l=0n,h=0n;for(let j=0;j<240;j++){let den=BigInt(2*j+1)*d**BigInt(2*j+1),x=P/den,y=C(P,den);if(j%2){l-=y;h-=x}else{l+=x;h+=y}}h+=C(P,481n*d**481n);return[l,h]}
let A=atan(2n),B=atan(3n),pl=4n*(A[0]+B[0]),pu=4n*(A[1]+B[1]);function root(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
let l=root(26n*pl*P),u=root(26n*pu*P)+1n,kTight=100n*pl*S/(13n*P),vl=10n*S*P/u,vu=C(10n*S*P,l),self=-C(13n*3900264921n*vu,1000000000n),k=24166097335305n;if(k>kTight)throw Error('kinetic bound');let a=4n*k/5n,b=5n*8677760000000n,E=1191354434813977n,U=1191349434813977n;
return Object.fromEntries(Object.entries({pl,pu,kTight,k,vl,vu,self,a,b,E,U,Q59:59n*a+b,Q60:60n*a+b,Q61:61n*a+b,D59:59n*a+b-E,D60:60n*a+b-E,D61:61n*a+b-E,gap:E-U}).map(([k,v])=>[k,String(v)]))}

function n26Census(){
 const V=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)V.push([x,y]);const norm=v=>v[0]*v[0]+v[1]*v[1],memo=Array.from({length:V.length+1},()=>Array(15).fill(Infinity));memo[V.length][0]=0;for(let i=V.length-1;i>=0;i--){memo[i][0]=0;for(let j=1;j<=14;j++)memo[i][j]=Math.min(memo[i+1][j],norm(V[i])+memo[i+1][j-1])}
 function subs(n,max){let out={};function dfs(i,left,k,A){if(!left){(out[k]??=[]).push(A.map(i=>V[i]));return}for(let j=i;j<=V.length-left;j++){let s=k+norm(V[j]);if(s+memo[j+1][left-1]<=max)dfs(j+1,left-1,s,[...A,j])}}dfs(0,n,0,[]);return out}
 let up=subs(14,35),dn=subs(12,26),groups=new Map,count={};const mom=(A,B)=>[0,1].map(j=>A.reduce((s,v)=>s+v[j],0)+B.reduce((s,v)=>s+v[j],0)).join(',');
 for(let [u,A]of Object.entries(up))for(let [d,B]of Object.entries(dn)){let k=+u+ +d;if(k>59)continue;for(let x of A)for(let y of B){let m=mom(x,y),a=groups.get(m)||[];a.push({ds:[x,y],k});groups.set(m,a);count[k]=(count[k]||0)+1}}
 const key=x=>x.ds.map(z=>z.map(v=>v.join(',')).sort().join(';')).join('|')+':'+x.k,sets=new Map([...groups].map(([m,a])=>[m,new Set(a.map(key))])),types={},cat={even:[0,0,0],highodd:[0,0,0],mixed:[0,0,0]};let maps=0;
 for(let [m,A]of groups){let sh=m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(','),kmin=Math.min(...A.map(x=>x.k)),kmax=Math.max(...A.map(x=>x.k)),c=kmin===58?'even':kmin===59?'highodd':'mixed';let r=types[sh]??={n:A.length,kmin,kmax,count:0,c};if(r.n!==A.length||r.kmin!==kmin||r.kmax!==kmax)throw Error('dims');r.count++;cat[c][0]++;cat[c][2]+=A.length;
 for(let s of [0,1])for(let a of [-1,1])for(let b of [-1,1]){let f=v=>[a*v[s],b*v[1-s]],tar=sets.get(f(m.split(',').map(Number)).join(','));for(let x of A){if(!tar?.has(key({ds:x.ds.map(y=>y.map(f)),k:x.k})))throw Error('D4');maps++}}
 for(let x of A)if((m.split(',').map(Number).reduce((a,b)=>a+b,0)-x.k)%2)throw Error('parity')}
 for(let [sh,t]of Object.entries(types))cat[t.c][1]++;
 return {groups,summary:{up:Object.fromEntries(Object.entries(up).map(([k,v])=>[k,v.length])),dn:Object.fromEntries(Object.entries(dn).map(([k,v])=>[k,v.length])),count,sectors:groups.size,maps,types,cat}}
}
function n26Peer(C,filter='all',R=6){
 const D=10n**12n,E=1191354434813977n,k=24166097335305n,vl=1106466806106n,vu=1106466806107n,self=-56101677711431n,a=19332877868244n,b=43388800000000n,W=2*R+1,N=2*W*W;
 const F=(x,d)=>x/d-(x<0n&&x%d?1n:0n),U=(x,d)=>-F(-x,d),abs=x=>x<0n?-x:x,max=(x,y)=>x>y?x:y,min=(x,y)=>x<y?x:y,isqrt=x=>{if(x<2n)return x;let t=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let q=(t+x/t)/2n;if(q>=t)return t;t=q}};
 const orb=[],id=(p,s)=>2*((p[0]+R)*W+p[1]+R)+s,pack=x=>String.fromCharCode(...x);
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let s=0;s<2;s++)orb.push({p:[x,y],s,k:x*x+y*y,high:Math.max(Math.abs(x),Math.abs(y))>2});
 const dist=(i,j)=>(orb[i].p[0]-orb[j].p[0])**2+(orb[i].p[1]-orb[j].p[1])**2,pk=(i,j)=>[orb[i].p[0]+orb[j].p[0],orb[i].p[1]+orb[j].p[1],orb[i].s+orb[j].s].join(':');
 const pairGroups=new Map;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let p=pk(i,j),v=pairGroups.get(p)||[];v.push([i,j]);pairGroups.set(p,v)}
 const rad=new Map;function radical(d){if(!rad.has(d)){if(d<=0)throw Error('zero');let dd=BigInt(d),L=isqrt(vl*vl/dd),h=isqrt(vu*vu/dd);if(dd*h*h<vu*vu)h++;rad.set(d,[L,h])}return rad.get(d)}
 const outputsCache=new Map;function outputs(p,q){let key=p*N+q;if(outputsCache.has(key))return outputsCache.get(key);let hi=new Map,low=[];
 for(let [c,d]of pairGroups.get(pk(p,q))){if(c===p||c===q||d===p||d===q)continue;let a0=orb[p].s===orb[c].s&&orb[q].s===orb[d].s,b0=orb[p].s===orb[d].s&&orb[q].s===orb[c].s;if(!a0&&!b0)throw Error('species');let e=a0?dist(p,c):0,f=b0?dist(p,d):0;if(e&&e===f)continue;let L=0n,H=0n;if(e){let [l,h]=radical(e);L+=l;H+=h}if(f){let [l,h]=radical(f);L-=h;H-=l}if(!L&&!H)continue;let z={c,d,L,H};if(orb[c].high&&orb[d].high)hi.set(c*N+d,z);else low.push(z)}
 let r={hi,low};outputsCache.set(key,r);return r}
 const den=K=>a*BigInt(K)+b-E;
 const product=(x,y,d)=>{let p=[x.L*y.L,x.L*y.H,x.H*y.L,x.H*y.H];return[F(p.reduce(min),d),U(p.reduce(max),d)]};
 let kern=new Map;function kernel(x,y,Kmin){let i=x.p*N+x.q,j=y.p*N+y.q,ky=[x.sp,Math.min(i,j),Math.max(i,j),Kmin].join(':');if(x.sp!==y.sp||pk(x.p,x.q)!==pk(y.p,y.q))throw Error('core invariant');if(kern.has(ky))return kern.get(ky);let A=outputs(x.p,x.q).hi,B=outputs(y.p,y.q).hi,L=0n,H=0n,n=0;for(let [k,z]of A){let t=B.get(k);if(!t)continue;let kc=x.sp+orb[z.c].k+orb[z.d].k;if(kc<Kmin||den(kc)<=0n)throw Error('high Q');let [l,h]=product(z,t,den(kc));L+=l;H+=h;n++}let q={L,H,n};kern.set(ky,q);return q}
 let tailCache=new Map;function tail(K,c,d,Kmin){let ky=[K,c,d,Kmin].join(':');if(tailCache.has(ky))return tailCache.get(ky);let val=0n;for(let m=BigInt(R+1-c);m<=128n;m++){let D=den(Math.max(Kmin,K+Number(2n*m*m-BigInt(d)*m)));if(D<=0n||4n*m<BigInt(d))throw Error('tail');val+=U(8n*vu*vu,m*D)}if(den(BigInt(K)+2n*129n**2n-BigInt(d)*129n)<a*129n**2n||258n<BigInt(d))throw Error('integral');val+=U(4n*vu*vu,a*128n**2n);tailCache.set(ky,val);return val}
 let results=[];
 for(let [sh,t]of Object.entries(C.summary.types))if(filter==='all'||filter===t.c||filter===sh){
 let arr=C.groups.get(sh).map(x=>({K:x.k,A:x.ds.flatMap((v,s)=>v.map(p=>id(p,s))).sort((a,b)=>b-a)})),n=arr.length,Kmin=t.kmin===58?60:61;
 if(den(Kmin)<=0n)throw Error('den');let parents=new Map(arr.map((x,i)=>[pack(x.A),i])),cores=new Map,kids=new Map,H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),diag=[],links=0,highLinks=0,inner=0,corePairs=0;
 for(let i=0;i<n;i++){let {K,A}=arr[i],occ=new Set(A),d=BigInt(K)*k+self;
 for(let j=0;j<26;j++)for(let l=j+1;l<26;l++){let p=A[l],q=A[j],u=orb[p],v=orb[q],sp=K-u.k-v.k,core=A.filter((_,i)=>i!==j&&i!==l),key=pack(core),sign=(l+j)%2?-1:1,c=Math.max(...u.p.map(Math.abs),...v.p.map(Math.abs)),d0=isqrt(4n*BigInt(dist(p,q)));if(d0*d0<4n*BigInt(dist(p,q)))d0++;
 if(u.p.some((x,i)=>Math.abs(x+v.p[i])>4)||c>2)throw Error('tail geom');
 let T=tail(K,c,Number(d0),Kmin),G=cores.get(key)||[];G.push({i,p,q,sp,sign,T});cores.set(key,G);if(u.s===v.s)d-=radical(dist(p,q))[1];
 let O=outputs(p,q);highLinks+=O.hi.size;
 for(let z of O.low){let {c,d,L,H:U}=z;if(occ.has(c)||occ.has(d))continue;let child=core.slice(),sg=sign;for(let x of [d,c]){let at=child.findIndex(y=>y<x);if(at<0)at=child.length;if(at%2)sg=-sg;child.splice(at,0,x)}if(sg<0)[L,U]=[-U,-L];let ky=pack(child),j2=parents.get(ky);if(j2!==undefined){if(H[i][j2]!==null)throw Error('duplicate P');H[i][j2]=[L,U];inner++;continue}let kc=sp+orb[c].k+orb[d].k;if(kc<Kmin||den(kc)<=0n)throw Error('low Q');let x=kids.get(ky)||{kc,V:[]};if(x.kc!==kc||x.V.some(y=>y.i===i))throw Error('duplicate Q');x.V.push({i,L,H:U});kids.set(ky,x);links++}
 }diag.push(d)}
 let tailRow=Array(n).fill(0n);
 for(let G of cores.values()){
 for(let x of G)for(let y of G)tailRow[x.i]+=U(x.T+y.T,2n);
 for(let j=0;j<G.length;j++)for(let l=j;l<G.length;l++){let x=G[j],y=G[l],v=kernel(x,y,Kmin),sg=x.sign*y.sign,L=sg>0?v.L:-v.H,H=sg>0?v.H:-v.L;GL[x.i][y.i]+=L;GU[x.i][y.i]+=H;if(j!==l){GL[y.i][x.i]+=L;GU[y.i][x.i]+=H}corePairs++}}
 for(let {kc,V}of kids.values())for(let j=0;j<V.length;j++)for(let l=j;l<V.length;l++){let x=V[j],y=V[l],[L,H]=product(x,y,den(kc));GL[x.i][y.i]+=L;GU[x.i][y.i]+=H;if(j!==l){GL[y.i][x.i]+=L;GU[y.i][x.i]+=H}}
 let M=Array.from({length:n},()=>Array(n).fill(0n)),rad=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i===j)M[i][i]=diag[i]-E-GU[i][i]-tailRow[i];else{let [l,h]=H[i][j]??[0n,0n],[l2,h2]=H[j][i]??[0n,0n];if(l!==l2||h!==h2||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error('Hermiticity');let lo=l-GU[i][j],hi=h-GL[i][j],mid=F(lo+hi,2n);M[i][j]=mid;rad[i]+=max(mid-lo,hi-mid);}
 for(let i=0;i<n;i++)M[i][i]-=rad[i];
 let gersh=M.map((v,i)=>v[i]-v.reduce((s,z,j)=>s+(i===j?0n:abs(z)),0n)),minG=gersh.reduce(min),piv=[],minRatio=null;if(t.c==='mixed'||minG<=0n){let P=M.map(x=>x.slice()),last=1n;for(let i=0;i<n;i++){let p=P[i][i];if(p<=0n)throw Error('negative Bareiss '+sh+' '+i);piv.push(String(p));let q=F(p,last);if(minRatio===null||q<minRatio)minRatio=q;for(let j=i+1;j<n;j++)for(let l=j;l<n;l++){let z=P[j][l]*p-P[j][i]*P[i][l];if(z%last)throw Error('Bareiss division');P[j][l]=P[l][j]=z/last}last=p}}
 results.push({shape:sh,K0:t.kmin,Kmax:t.kmax,n,count:t.count,Kmin,links,highLinks,children:kids.size,cores:cores.size,corePairs,inner,minG:String(minG),pivots:piv.length,minRatio:minRatio===null?null:String(minRatio),pass:true,diag:diag.map(String),tailRow:tailRow.map(String),mat:M.map(r=>r.map(String)),gersh:gersh.map(String),piv})
 if(typeof notify==='function')notify({shape:sh,n,K0:t.kmin,links,highLinks,children:kids.size,cores:cores.size,inner,minG:String(minG),pivots:piv.length})
 }
 return results
}
assert.deepEqual(n26Constants(),anc.constants);const C=n26Census();assert.deepEqual(C.summary,anc.census);let sel=process.argv[2]||'all';for(let typ of ['even','highodd','mixed'])if(sel==='all'||sel===typ){let r=n26Peer(C,typ),expected=typ==='mixed'?['41','32','21','10'].map(x=>json('peer/mixed-'+x+'.json')):json('peer/'+typ+'.json');for(let t of r){let exp=expected.find(x=>x.shape===t.shape);assert.deepEqual(t,exp)}console.log(JSON.stringify({typ,reps:r.length,pivots:r.reduce((s,x)=>s+x.pivots,0),minG:r.reduce((a,b)=>BigInt(a.minG)<BigInt(b.minG)?a:b).minG}));}
