function prep(L){
let N=1<<L,pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);let mask=N-1,orbits=[[-1,-1]];for(let i=0;i<Math.ceil(L/2);i++)for(let j=i;j<Math.ceil(L/2);j++)orbits.push([i,j]);
return orbits.map(([hr,hc])=>{let hole=(r,c)=>r===hr&&c===hc, rows=[],near=[],vertical=[], counts=[0,0,0,0],mult=0;
for(let r=0;r<L;r++)for(let c=0;c<L;c++){let u=Math.min(r,L-1-r),v=Math.min(c,L-1-c);if(Math.min(u,v)===hr&&Math.max(u,v)===hc)mult++}
for(let r=0;r<L;r++){let m1=0,m2=0;for(let j=0;j<L;j++){if(j+1<L&&!hole(r,j)&&!hole(r,j+1))m1|=1<<j;else if(j+1<L)counts[0]++;if(j+2<L&&!hole(r,j)&&!hole(r,j+2))m2|=1<<j;else if(j+2<L)counts[2]++}
let a=new Int8Array(N),b=new Int8Array(N);for(let x=0;x<N;x++){a[x]=pc[m1]-2*pc[(x^(x>>1))&m1];b[x]=pc[m2]-2*pc[(x^(x>>2))&m2]}rows.push([a,b]);
if(r>0){let m0=0,mp=0,mm=0,m4=0,mp2=0,mm2=0;for(let j=0;j<L;j++){if(!hole(r-1,j)&&!hole(r,j))m0|=1<<j;else counts[0]++;
if(j+2<L){if(!hole(r-1,j)&&!hole(r,j+2))mp2|=1<<j;if(!hole(r-1,j+2)&&!hole(r,j))mm2|=1<<j;}if(j+1<L){if(!hole(r-1,j)&&!hole(r,j+1))mp|=1<<j;else counts[1]++;if(!hole(r-1,j+1)&&!hole(r,j))mm|=1<<j;else counts[1]++;if(!hole(r-1,j)&&!hole(r-1,j+1)&&!hole(r,j)&&!hole(r,j+1))m4|=1<<j;else counts[3]++}}
let a=new Int8Array(N*N),b=new Int8Array(N*N),c=new Int8Array(N*N),d=new Int8Array(N*N);for(let x=0;x<N;x++)for(let y=0;y<N;y++){let k=x*N+y;a[k]=pc[m0]-2*pc[(x^y)&m0];b[k]=pc[mp]+pc[mm]-2*(pc[(x^(y>>1))&mp]+pc[((x>>1)^y)&mm]);c[k]=pc[m4]-2*pc[(x^y^((x^y)>>1))&m4];d[k]=pc[mp2]+pc[mm2]-2*(pc[(x^(y>>2))&mp2]+pc[((x>>2)^y)&mm2])}near.push([a,b,c,d]);}
if(r>=2){let v=[];for(let j=0;j<L;j++){let h=hole(r-2,j)||hole(r,j);v.push(h);if(h)counts[2]++}vertical.push(v);}}
let trans=[];for(let r=2;r<L;r++){let T=[];for(let j=0;j<L;j++){let M=j===L-1?N:2*N,ids=new Int32Array(M),wc=new Int8Array(M),kc=new Int8Array(M),mask=(1<<(j+1))-1;for(let i=0;i<M;i++){let uj=(i>>j)&1,ul=j?((i>>(j-1))&1):0,ur=j+1<L?((i>>(j+1))&1):0;ids[i]=(i&mask)|((i&~((1<<(j+2))-1)));wc[i]=hole(r-2,j)||hole(r,j)?0:1-2*uj;kc[i]=0;if(j&&!hole(r-2,j)&&!hole(r,j-1))kc[i]+=1-2*ul;if(j+1<L&&!hole(r-2,j)&&!hole(r,j+1))kc[i]+=1-2*ur;}T.push([ids,wc,kc])}trans.push(T)}return {N,L,hr,hc,rows,near,vertical,counts,mult,trans};})}
function part(o,p,obs){let {N,L,rows,near,vertical}=o, w=rows.map(([a,b])=>Float64Array.from(a,(x,i)=>Math.exp(2*(p[0]*x+p[2]*b[i])))),A=near.map(([a,b,c,d])=>Float64Array.from(a,(x,i)=>Math.exp(2*(p[0]*x+p[1]*b[i]+p[3]*c[i]+p[4]*d[i]))));
let v=new Float64Array(N*N),g=obs?new Float64Array(N*N):null,d=new Float64Array(N*N),e=obs?new Float64Array(N*N):null;
for(let s=0;s<N;s++)for(let t=0;t<N;t++){let k=t*N+s;v[k]=w[0][s]*w[1][t]*A[0][s*N+t];if(obs)g[k]=v[k]*(rows[0][0][s]+rows[1][0][t]+near[0][0][s*N+t])}
let xx=new Float64Array(2*N),yy=new Float64Array(2*N),gx=new Float64Array(2*N),gy=new Float64Array(2*N),ws=[];for(let r=2;r<L;r++)ws.push(o.trans[r-2].map(([ids,wc,kc])=>Float64Array.from(wc,(x,i)=>Math.exp(2*(p[2]*x+p[4]*kc[i])))));
for(let r=2;r<L;r++){for(let t=0;t<N;t++){let off=t*N;for(let s=0;s<N;s++){xx[2*s]=xx[2*s+1]=v[off+s];if(obs)gx[2*s]=gx[2*s+1]=g[off+s]}
for(let j=0;j<L;j++){let [ids]=o.trans[r-2][j],W=ws[r-2][j],bit=1<<(j+1);
for(let i=0;i<ids.length;i++){let k=ids[i],a=W[i];yy[i]=a*xx[k]+xx[k|bit]/a;if(obs)gy[i]=a*gx[k]+gx[k|bit]/a}
[xx,yy]=[yy,xx];if(obs)[gx,gy]=[gy,gx]}
for(let u=0;u<N;u++){v[off+u]=xx[u];if(obs)g[off+u]=gx[u]}
for(let u=0;u<N;u++){let f=A[r-1][off+u]*w[r][u],k=u*N+t;d[k]=v[off+u]*f;if(obs)e[k]=g[off+u]*f+d[k]*(rows[r][0][u]+near[r-1][0][off+u])}}
[v,d]=[d,v];if(obs)[g,e]=[e,g]}
let Z=v.reduce((s,x)=>s+x,0),G=obs?g.reduce((s,x)=>s+x,0):0;return [Z,G]}
function energy(O,p){let [Z,G]=part(O[0],p,true),X=0;for(let i=1;i<O.length;i++)X+=O[i].mult*part(O[i],p,false)[0];return -(G+3*X)/(Z*O[0].L**2)}
