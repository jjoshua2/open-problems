const S=2**44,BASE=2**22;
function splitProd(a,b){if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||a<0||b<0||a>4*S||b>4*S)throw Error("operand");let ah=Math.floor(a/BASE),al=a-ah*BASE,bh=Math.floor(b/BASE),bl=b-bh*BASE,p=al*bl,m=ah*bl+al*bh+Math.floor(p/BASE),q=ah*bh+Math.floor(m/BASE),r=(m%BASE)*BASE+p%BASE;return [q,r]}
function mulLo(a,b){return splitProd(a,b)[0]}function mulHi(a,b){let [q,r]=splitProd(a,b);return q+Number(r!==0)}function avgLo(a,b,c,d){let [p,r]=splitProd(a,b),[q,s]=splitProd(c,d),carry=Number(r+s>=S);return Math.floor((p+q+carry)/2)}function avgHi(a,b,c,d){let [p,r]=splitProd(a,b),[q,s]=splitProd(c,d),v=p+q+Number(r+s>=S),rem=(r+s)%S;return Math.floor(v/2)+Number(v%2!==0||rem!==0)}
function testLimb(){let seed=101,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed},val=()=>rand()*16384+(rand()%16384),n=0;for(let i=0;i<10000;i++){let a=val(),b=val(),c=val(),d=val();if(i===0)a=b=c=d=4*S;let B=BigInt(S),x=BigInt(a)*BigInt(b),y=BigInt(c)*BigInt(d);if(mulLo(a,b)!==Number(x/B)||mulHi(a,b)!==Number((x+B-1n)/B)||avgLo(a,b,c,d)!==Number((x+y)/(2n*B))||avgHi(a,b,c,d)!==Number((x+y+2n*B-1n)/(2n*B)))throw Error("limb");n++}return n}

function prepAlt(L){let N=1<<L,all=[[-1,-1]],sites=L*L;for(let i=0;i<Math.ceil(L/2);i++)for(let j=i;j<Math.ceil(L/2);j++)all.push([i,j]);return all.map(([hr,hc])=>{let hole=hr<0?-1:hr*L+hc,edges=[];for(let i=0;i<sites;i++)for(let j=i+1;j<sites;j++){if(i===hole||j===hole)continue;let dx=Math.abs(i%L-j%L),dy=Math.abs(Math.floor(i/L)-Math.floor(j/L)),k=dx+dy===1?0:dx===1&&dy===1?1:dx+dy===2?2:dx*dy===2&&dx+dy===3?4:-1;if(k>=0)edges.push({i,j,k,ri:Math.floor(i/L),rj:Math.floor(j/L),ci:i%L,cj:j%L})}let rows=[],near=[],trans=[],mult=0,sg=(x,i,y,j)=>((x>>i&1)===(y>>j&1)?1:-1);for(let i=0;i<sites;i++){let r=Math.floor(i/L),c=i%L,u=Math.min(r,L-1-r),v=Math.min(c,L-1-c);if(Math.min(u,v)===hr&&Math.max(u,v)===hc)mult++}for(let r=0;r<L;r++){let es=edges.filter(e=>e.ri===r&&e.rj===r),arr=[new Int8Array(N),new Int8Array(N)];for(let x=0;x<N;x++)for(let e of es)arr[e.k===0?0:1][x]+=sg(x,e.ci,x,e.cj);rows.push(arr);if(r){let es=edges.filter(e=>e.ri===r-1&&e.rj===r),arr=Array.from({length:4},()=>new Int8Array(N*N));for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let e of es)arr[e.k===0?0:e.k===1?1:3][x*N+y]+=sg(x,e.ci,y,e.cj);near.push(arr)}if(r>=2){let es=edges.filter(e=>e.ri===r-2&&e.rj===r),T=[];for(let j=0;j<L;j++){let M=j===L-1?N:2*N,ids=new Int32Array(M),wc=new Int8Array(M),kc=new Int8Array(M),ed=es.filter(e=>e.ci===j),bit=1<<(j+1);for(let i=0;i<M;i++){ids[i]=i&~bit;for(let e of ed){let score=(i>>e.cj)&1?-1:1;if(e.k===2)wc[i]+=score;else kc[i]+=score}}T.push([ids,wc,kc])}trans.push(T)}}return{N,L,hr,hc,rows,near,trans,mult}})}
const SB=BigInt(S), ratios=[[13n,11n],[34n,33n],[50n,49n],[1n,1n],[85n,84n]];
const lo=x=>Math.max(0,Math.floor(x)-1),hi=x=>Math.ceil(x)+1;
function ratio(counts,power=2){let n=1n,d=1n;for(let i=0;i<counts.length;i++){if(counts[i]<0||!Number.isSafeInteger(counts[i]))throw Error("count");n*=ratios[i][1]**BigInt(power*counts[i]);d*=ratios[i][0]**BigInt(power*counts[i])}return [Number(n*SB/d),Number((n*SB+d-1n)/d)]}
function makeWeights(arr,idx){let a=arr[0].length,outl=new Float64Array(a),outh=new Float64Array(a),cache=new Map();for(let i=0;i<a;i++){let cs=[0,0,0,0,0];for(let j=0;j<arr.length;j++)cs[idx[j]]=(arr[j][0]-arr[j][i])/2;let k=cs.join(",");let w=cache.get(k);if(!w){w=ratio(cs);cache.set(k,w)}outl[i]=w[0];outh[i]=w[1]}return [outl,outh]}
function intervalPart(o,obs){
let {N,L,rows,near,trans,hr,hc}=o,hole=(r,c)=>r===hr&&c===hc,w=rows.map(a=>makeWeights(a,[0,2])),A=near.map(a=>makeWeights(a,[0,1,3,4]));
let T=trans.map((t,r)=>t.map(([ids,wc,kc],j)=>{let a0=Number(!hole(r,j)&&!hole(r+2,j)),a1=Number(j>0&&!hole(r,j)&&!hole(r+2,j-1))+Number(j+1<L&&!hole(r,j)&&!hole(r+2,j+1));let a=new Float64Array(ids.length),b=new Float64Array(ids.length),c=new Float64Array(ids.length),d=new Float64Array(ids.length),cache=new Map();for(let i=0;i<ids.length;i++){let k=wc[i]+","+kc[i],v=cache.get(k);if(!v){v=[...ratio([0,0,(a0-wc[i])/2,0,(a1-kc[i])/2]),...ratio([0,0,(a0+wc[i])/2,0,(a1+kc[i])/2])];cache.set(k,v)}[a[i],b[i],c[i],d[i]]=v}return [ids,a,b,c,d]}));
let v=new Float64Array(N*N),V=new Float64Array(N*N),g=new Float64Array(N*N),G=new Float64Array(N*N),d=new Float64Array(N*N),D=new Float64Array(N*N),e=new Float64Array(N*N),E=new Float64Array(N*N);
let exponent=0,maxval=0;
for(let s=0;s<N;s++)for(let t=0;t<N;t++){let k=t*N+s,l=s*N+t;
v[k]=mulLo(mulLo(w[0][0][s],w[1][0][t]),A[0][0][l]);V[k]=mulHi(mulHi(w[0][1][s],w[1][1][t]),A[0][1][l]);
if(obs){let c=(rows[0][0][0]+rows[0][0][s]+rows[1][0][0]+rows[1][0][t]+near[0][0][0]+near[0][0][l])/2;g[k]=Math.floor(v[k]*c/128);G[k]=Math.ceil(V[k]*c/128)}}
let xx=new Float64Array(2*N),XX=new Float64Array(2*N),yy=new Float64Array(2*N),YY=new Float64Array(2*N),gx=new Float64Array(2*N),GX=new Float64Array(2*N),gy=new Float64Array(2*N),GY=new Float64Array(2*N);
for(let r=2;r<L;r++){maxval=0;for(let t=0;t<N;t++){let off=t*N;for(let s=0;s<N;s++){xx[2*s]=xx[2*s+1]=v[off+s];XX[2*s]=XX[2*s+1]=V[off+s];if(obs){gx[2*s]=gx[2*s+1]=g[off+s];GX[2*s]=GX[2*s+1]=G[off+s]}}
for(let j=0;j<L;j++){let [ids,a,b,c,d]=T[r-2][j],bit=1<<(j+1);
for(let i=0;i<ids.length;i++){let k=ids[i],q=k|bit;yy[i]=avgLo(a[i],xx[k],c[i],xx[q]);YY[i]=avgHi(b[i],XX[k],d[i],XX[q]);if(obs){gy[i]=avgLo(a[i],gx[k],c[i],gx[q]);GY[i]=avgHi(b[i],GX[k],d[i],GX[q])}}
[xx,yy]=[yy,xx];[XX,YY]=[YY,XX];if(obs){[gx,gy]=[gy,gx];[GX,GY]=[GY,GX]}}
for(let u=0;u<N;u++){let k=u*N+t,l=off+u;
let a=mulLo(A[r-1][0][l],w[r][0][u]),b=mulHi(A[r-1][1][l],w[r][1][u]);
d[k]=mulLo(xx[u],a);D[k]=mulHi(XX[u],b);if(D[k]>maxval)maxval=D[k];
if(obs){let c=(rows[r][0][0]+rows[r][0][u]+near[r-1][0][0]+near[r-1][0][l])/2;
e[k]=mulLo(gx[u],a)+Math.floor(d[k]*c/128);E[k]=mulHi(GX[u],b)+Math.ceil(D[k]*c/128)}}
}
let fac=1,k=0;while(maxval*fac<S/4){fac*=2;k++;if(k>44)throw Error("underflow")};if(maxval*fac>S*2)throw Error("scale");
for(let i=0;i<d.length;i++){d[i]*=fac;D[i]*=fac;if(obs){e[i]*=fac;E[i]*=fac}if(!Number.isSafeInteger(d[i])||!Number.isSafeInteger(D[i])||d[i]>D[i]||D[i]>2*S||obs&&(!Number.isSafeInteger(e[i])||!Number.isSafeInteger(E[i])||e[i]>E[i]||E[i]>2*S))throw Error("integer bounds")}
exponent-=k;[v,d]=[d,v];[V,D]=[D,V];if(obs){[g,e]=[e,g];[G,E]=[E,G]}}
function sum(a){return a.reduce((s,x)=>s+BigInt(x),0n)}
return {l:sum(v).toString(),u:sum(V).toString(),al:obs?sum(g).toString():"0",au:obs?sum(G).toString():"0",exponent,hr,hc,mult:o.mult};
}
function calc(L){let O=prepAlt(L),out=[];for(let i=0;i<O.length;i++){let r=intervalPart(O[i],i===0);out.push(r);if(i===0||L===8){} }return out}

// Replay in hosted JS or Node: calc(3), calc(4), calc(8).
