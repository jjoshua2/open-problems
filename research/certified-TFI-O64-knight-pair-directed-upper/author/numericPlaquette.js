function prep(L){
let N=1<<L,pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);let mask=N-1,orbits=[[-1,-1]];for(let i=0;i<Math.ceil(L/2);i++)for(let j=i;j<Math.ceil(L/2);j++)orbits.push([i,j]);
return orbits.map(([hr,hc])=>{let hole=(r,c)=>r===hr&&c===hc, rows=[],near=[],vertical=[], counts=[0,0,0,0],mult=0;
for(let r=0;r<L;r++)for(let c=0;c<L;c++){let u=Math.min(r,L-1-r),v=Math.min(c,L-1-c);if(Math.min(u,v)===hr&&Math.max(u,v)===hc)mult++}
for(let r=0;r<L;r++){let m1=0,m2=0;for(let j=0;j<L;j++){if(j+1<L&&!hole(r,j)&&!hole(r,j+1))m1|=1<<j;else if(j+1<L)counts[0]++;if(j+2<L&&!hole(r,j)&&!hole(r,j+2))m2|=1<<j;else if(j+2<L)counts[2]++}
let a=new Int8Array(N),b=new Int8Array(N);for(let x=0;x<N;x++){a[x]=pc[m1]-2*pc[(x^(x>>1))&m1];b[x]=pc[m2]-2*pc[(x^(x>>2))&m2]}rows.push([a,b]);
if(r>0){let m0=0,mp=0,mm=0,m4=0;for(let j=0;j<L;j++){if(!hole(r-1,j)&&!hole(r,j))m0|=1<<j;else counts[0]++;
if(j+1<L){if(!hole(r-1,j)&&!hole(r,j+1))mp|=1<<j;else counts[1]++;if(!hole(r-1,j+1)&&!hole(r,j))mm|=1<<j;else counts[1]++;if(!hole(r-1,j)&&!hole(r-1,j+1)&&!hole(r,j)&&!hole(r,j+1))m4|=1<<j;else counts[3]++}}
let a=new Int8Array(N*N),b=new Int8Array(N*N),c=new Int8Array(N*N);for(let x=0;x<N;x++)for(let y=0;y<N;y++){let k=x*N+y;a[k]=pc[m0]-2*pc[(x^y)&m0];b[k]=pc[mp]+pc[mm]-2*(pc[(x^(y>>1))&mp]+pc[((x>>1)^y)&mm]);c[k]=pc[m4]-2*pc[(x^y^((x^y)>>1))&m4]}near.push([a,b,c]);}
if(r>=2){let v=[];for(let j=0;j<L;j++){let h=hole(r-2,j)||hole(r,j);v.push(h);if(h)counts[2]++}vertical.push(v)}}
return {N,L,hr,hc,rows,near,vertical,counts,mult};})}
function part(o,p,obs){let {N,L,rows,near,vertical}=o, w=rows.map(([a,b])=>Float64Array.from(a,(x,i)=>Math.exp(2*(p[0]*x+p[2]*b[i])))),A=near.map(([a,b,c])=>Float64Array.from(a,(x,i)=>Math.exp(2*(p[0]*x+p[1]*b[i]+p[3]*c[i]))));
let v=new Float64Array(N*N),g=obs?new Float64Array(N*N):null,d=new Float64Array(N*N),e=obs?new Float64Array(N*N):null;
for(let s=0;s<N;s++)for(let t=0;t<N;t++){let k=t*N+s;v[k]=w[0][s]*w[1][t]*A[0][s*N+t];if(obs)g[k]=v[k]*(rows[0][0][s]+rows[1][0][t]+near[0][0][s*N+t])}
let a=Math.exp(2*p[2]),b=1/a;
for(let r=2;r<L;r++){for(let t=0;t<N;t++){let off=t*N;
for(let j=0;j<L;j++){let z=1<<j,aa=vertical[r-2][j]?1:a,bb=vertical[r-2][j]?1:b;
for(let k=0;k<N;k+=2*z)for(let l=0;l<z;l++){let i=off+k+l,h=i+z,x=v[i],y=v[h];v[i]=aa*x+bb*y;v[h]=bb*x+aa*y;if(obs){x=g[i];y=g[h];g[i]=aa*x+bb*y;g[h]=bb*x+aa*y}}}
for(let u=0;u<N;u++){let f=A[r-1][off+u]*w[r][u],k=u*N+t;d[k]=v[off+u]*f;if(obs)e[k]=g[off+u]*f+d[k]*(rows[r][0][u]+near[r-1][0][off+u])}}
[v,d]=[d,v];if(obs)[g,e]=[e,g]}
let Z=v.reduce((s,x)=>s+x,0),G=obs?g.reduce((s,x)=>s+x,0):0;return [Z,G]}
function energy(O,p){let [Z,G]=part(O[0],p,true),X=0;for(let i=1;i<O.length;i++)X+=O[i].mult*part(O[i],p,false)[0];return -(G+3*X)/(Z*O[0].L**2)}
