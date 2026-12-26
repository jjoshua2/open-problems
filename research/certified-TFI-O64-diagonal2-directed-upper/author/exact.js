function shapes(base){let S=new Map();for(let swap of [0,1])for(let a of [-1,1])for(let b of [-1,1]){let x=base.map(([r,c])=>swap?[a*c,b*r]:[a*r,b*c]),m=Math.min(...x.map(e=>e[0])),n=Math.min(...x.map(e=>e[1]));x=x.map(([r,c])=>[r-m,c-n]).sort((u,v)=>u[0]-v[0]||u[1]-v[1]);S.set(JSON.stringify(x),x)}return [...S.values()]}
const LS=[shapes([[0,0],[1,0],[2,0],[2,1]]),shapes([[0,0],[1,0],[1,1],[2,1]])];
function addLS(O){for(let o of O){let {L,N,hr,hc}=o,ok=(r,c)=>r!==hr||c!==hc,pc=new Uint8Array(4*N);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]^(i&1);o.ls=[];for(let r=2;r<L;r++)o.ls.push(Array.from({length:L},()=>[[],[]]));for(let k=0;k<2;k++){let near=Array.from({length:L-1},()=>[]);for(let shape of LS[k]){let h=Math.max(...shape.map(e=>e[0]))+1,w=Math.max(...shape.map(e=>e[1]))+1;for(let r=0;r+h<=L;r++)for(let c=0;c+w<=L;c++){let e=shape.map(([a,b])=>[r+a,c+b]);if(!e.every(([a,b])=>ok(a,b)))continue;if(h===2){let m=0,n=0;for(let [a,b] of e)if(a===r)m|=1<<b;else n|=1<<b;near[r].push([m,n]);}else if(h===3){let j=Math.min(...e.filter(([a])=>a===r).map(e=>e[1])),mi=0,mt=0;for(let [a,b] of e){if(a===r){if(b===j)continue;if(b!==j+1)throw Error('old dependency');mi|=1<<(b+(j===L-2?1:2))}else if(a===r+1){if(b<j-1||b>j+1)throw Error('mid dependency');mt|=1<<(b-j+1)}else{if(b>j+1)throw Error('new dependency');mi|=1<<b}}o.ls[r][j][k].push([mi,mt])}else throw Error('span')}}for(let r=0;r<L-1;r++){let v=new Int8Array(N*N);for(let x=0;x<N;x++)for(let y=0;y<N;y++){let z=0;for(let [m,n] of near[r])z+=1-2*(pc[x&m]^pc[y&n]);v[x*N+y]=z}o.near[r].push(v)}}o.lsCounts=o.ls.map(r=>r.map(l=>l.map(es=>es.length)));o.ls=o.ls.map((r,ri)=>r.map((l,j)=>{let length=o.trans[ri][j][0].length;return Array.from({length:8},(_,m)=>l.map(es=>{let a=new Int8Array(length);for(let i=0;i<length;i++){let z=0;for(let [mi,mt] of es)z+=1-2*(pc[i&mi]^pc[m&mt]);a[i]=z}return a}))}));}return O}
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
let trans=[];for(let r=2;r<L;r++){let T=[];for(let j=0;j<L;j++){let M=j===L-1?N:j===L-2?2*N:4*N,ids=new Int32Array(M),wc=new Int8Array(M),kc=new Int8Array(M),dc=new Int8Array(M),mask=(1<<(j+2))-1;for(let i=0;i<M;i++){let uj=(i>>j)&1,ul=j?((i>>(j-1))&1):0,ur=j+1<L?((i>>(j+1))&1):0;ids[i]=j===L-1?i:j===L-2?(i&(N-1))|((i&~(N-1))<<1):(i&mask)|(i&~((1<<(j+3))-1));wc[i]=hole(r-2,j)||hole(r,j)?0:1-2*uj;kc[i]=0;dc[i]=0;if(j&&!hole(r-2,j)&&!hole(r,j-1))kc[i]+=1-2*ul;if(j+1<L&&!hole(r-2,j)&&!hole(r,j+1))kc[i]+=1-2*ur;if(j>=2&&!hole(r-2,j)&&!hole(r,j-2))dc[i]+=1-2*((i>>(j-2))&1);if(j+2<L&&!hole(r-2,j)&&!hole(r,j+2))dc[i]+=1-2*((i>>(j+2))&1);}T.push([ids,wc,kc,dc])}trans.push(T)}return {N,L,hr,hc,rows,near,vertical,counts,mult,trans};})}

function augT(O){for(let o of O){let {L,N,hr,hc}=o,ok=(r,c)=>r!==hr||c!==hc;for(let r=1;r<L;r++){let a=new Int8Array(N*N);for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let j=1;j<L-1;j++){if(ok(r-1,j)&&ok(r,j-1)&&ok(r,j)&&ok(r,j+1))a[x*N+y]+=1-2*(((x>>j)^(y>>(j-1))^(y>>j)^(y>>(j+1)))&1);if(ok(r,j)&&ok(r-1,j-1)&&ok(r-1,j)&&ok(r-1,j+1))a[x*N+y]+=1-2*(((y>>j)^(x>>(j-1))^(x>>j)^(x>>(j+1)))&1)}o.near[r-1].push(a)}}return O}

const S=2**44, SB=BigInt(S);const ratios=[[4993n,4211n],[4844n,4695n],[4745n,4657n],[2073n,2075n],[3866n,3825n],[1n,1n],[3269n,3274n],[4825n,4828n],[2719n,2721n],[4567n,4543n]];
function guard(x){if(!(x>=0&&x<=4*S-4))throw Error('directed operation magnitude');return x} const lo=x=>Math.max(0,Math.floor(guard(x))-1),hi=x=>Math.ceil(guard(x))+1;
function ratio(counts,power=2){let n=1n,d=1n;for(let i=0;i<counts.length;i++){if(counts[i]<0||!Number.isSafeInteger(counts[i]))throw Error("count");n*=ratios[i][1]**BigInt(power*counts[i]);d*=ratios[i][0]**BigInt(power*counts[i])}return [guard(Number(n*SB/d)),guard(Number((n*SB+d-1n)/d))]}
function makeWeights(arr,idx){let a=arr[0].length,outl=new Float64Array(a),outh=new Float64Array(a),cache=new Map();for(let i=0;i<a;i++){let cs=Array(ratios.length).fill(0);for(let j=0;j<arr.length;j++)cs[idx[j]]=(arr[j][0]-arr[j][i])/2;let k=cs.join(",");let w=cache.get(k);if(!w){w=ratio(cs);cache.set(k,w)}outl[i]=w[0];outh[i]=w[1]}return [outl,outh]}
function intervalPart(o,obs){
let {N,L,rows,near,trans,hr,hc}=o,hole=(r,c)=>r===hr&&c===hc,w=rows.map(a=>makeWeights(a,[0,2])),A=near.map(a=>makeWeights(a,[0,1,3,4,6,7,8]));
let T=trans.map((t,r)=>t.map(([ids,wc,kc,dc],j)=>{let a0=Number(!hole(r,j)&&!hole(r+2,j)),a1=Number(j>0&&!hole(r,j)&&!hole(r+2,j-1))+Number(j+1<L&&!hole(r,j)&&!hole(r+2,j+1));let dm=Number(j>0&&j<L-1&&!hole(r,j)&&!hole(r+2,j)&&!hole(r+1,j-1)&&!hole(r+1,j+1)),tl=Number(j>0&&!hole(r,j)&&!hole(r+2,j)&&!hole(r+1,j)&&!hole(r+1,j-1)),tr=Number(j+1<L&&!hole(r,j)&&!hole(r+2,j)&&!hole(r+1,j)&&!hole(r+1,j+1)),cache=new Map(),out=[];let [lc,sc]=o.lsCounts[r][j],dcnt=Number(j>=2&&!hole(r,j)&&!hole(r+2,j-2))+Number(j+2<L&&!hole(r,j)&&!hole(r+2,j+2));for(let m=0;m<8;m++){let [ls,ss]=o.ls[r][j][m],ds=dm*(1-2*((m^(m>>2))&1)),ts=tl*(1-2*((m^(m>>1))&1))+tr*(1-2*(((m>>1)^(m>>2))&1)),a=new Float64Array(ids.length),b=new Float64Array(ids.length),c=new Float64Array(ids.length),d=new Float64Array(ids.length);for(let i=0;i<ids.length;i++){let k=wc[i]+","+kc[i]+","+ds+","+ts+","+ls[i]+","+ss[i]+","+dc[i],v=cache.get(k);if(!v){v=[...ratio([0,0,(a0-wc[i])/2,0,(a1-kc[i])/2,(dm-wc[i]*ds)/2,(tl+tr-wc[i]*ts)/2,(lc-ls[i])/2,(sc-ss[i])/2,(dcnt-dc[i])/2]),...ratio([0,0,(a0+wc[i])/2,0,(a1+kc[i])/2,(dm+wc[i]*ds)/2,(tl+tr+wc[i]*ts)/2,(lc+ls[i])/2,(sc+ss[i])/2,(dcnt+dc[i])/2])];cache.set(k,v)}[a[i],b[i],c[i],d[i]]=v}out.push([ids,a,b,c,d])}return out}));
let v=new Float64Array(N*N),V=new Float64Array(N*N),g=new Float64Array(N*N),G=new Float64Array(N*N),d=new Float64Array(N*N),D=new Float64Array(N*N),e=new Float64Array(N*N),E=new Float64Array(N*N);
let exponent=0,maxval=0;
for(let s=0;s<N;s++)for(let t=0;t<N;t++){let k=t*N+s,l=s*N+t;
v[k]=lo(lo(w[0][0][s]*w[1][0][t]/S)*A[0][0][l]/S);V[k]=hi(hi(w[0][1][s]*w[1][1][t]/S)*A[0][1][l]/S);
if(obs){let c=(rows[0][0][0]+rows[0][0][s]+rows[1][0][0]+rows[1][0][t]+near[0][0][0]+near[0][0][l])/2;g[k]=lo(v[k]*c/128);G[k]=hi(V[k]*c/128)}}
let xx=new Float64Array(4*N),XX=new Float64Array(4*N),yy=new Float64Array(4*N),YY=new Float64Array(4*N),gx=new Float64Array(4*N),GX=new Float64Array(4*N),gy=new Float64Array(4*N),GY=new Float64Array(4*N);
for(let r=2;r<L;r++){maxval=0;for(let t=0;t<N;t++){let off=t*N;for(let s=0;s<N;s++){xx[4*s]=xx[4*s+1]=xx[4*s+2]=xx[4*s+3]=v[off+s];XX[4*s]=XX[4*s+1]=XX[4*s+2]=XX[4*s+3]=V[off+s];if(obs){gx[4*s]=gx[4*s+1]=gx[4*s+2]=gx[4*s+3]=g[off+s];GX[4*s]=GX[4*s+1]=GX[4*s+2]=GX[4*s+3]=G[off+s]}}
for(let j=0;j<L;j++){let m=((t>>Math.max(0,j-1))&1)|(((t>>j)&1)<<1)|(((t>>(j+1))&1)<<2),[ids,a,b,c,d]=T[r-2][j][m],bit=1<<(j===L-1?j+1:j+2);
for(let i=0;i<ids.length;i++){let k=ids[i],q=k|bit;yy[i]=lo((a[i]*xx[k]+c[i]*xx[q])/(2*S));YY[i]=hi((b[i]*XX[k]+d[i]*XX[q])/(2*S));if(obs){gy[i]=lo((a[i]*gx[k]+c[i]*gx[q])/(2*S));GY[i]=hi((b[i]*GX[k]+d[i]*GX[q])/(2*S))}}
[xx,yy]=[yy,xx];[XX,YY]=[YY,XX];if(obs){[gx,gy]=[gy,gx];[GX,GY]=[GY,GX]}}
for(let u=0;u<N;u++){let k=u*N+t,l=off+u;
let a=lo(A[r-1][0][l]*w[r][0][u]/S),b=hi(A[r-1][1][l]*w[r][1][u]/S);
d[k]=lo(xx[u]*a/S);D[k]=hi(XX[u]*b/S);if(D[k]>maxval)maxval=D[k];
if(obs){let c=(rows[r][0][0]+rows[r][0][u]+near[r-1][0][0]+near[r-1][0][l])/2;
e[k]=guard(lo(gx[u]*a/S)+lo(d[k]*c/128));E[k]=guard(hi(GX[u]*b/S)+hi(D[k]*c/128))}}
}
let fac=1,k=0;while(maxval*fac<S/4){fac*=2;k++;if(k>44)throw Error("underflow")};if(maxval*fac>S*2)throw Error("scale");
for(let i=0;i<d.length;i++){d[i]*=fac;D[i]*=fac;if(obs){e[i]*=fac;E[i]*=fac}if(!Number.isSafeInteger(d[i])||!Number.isSafeInteger(D[i])||d[i]>D[i]||D[i]>2*S||obs&&(!Number.isSafeInteger(e[i])||!Number.isSafeInteger(E[i])||e[i]>E[i]||E[i]>2*S))throw Error("integer bounds")}
exponent-=k;[v,d]=[d,v];[V,D]=[D,V];if(obs){[g,e]=[e,g];[G,E]=[E,G]}}
function sum(a){return a.reduce((s,x)=>s+BigInt(x),0n)}
return {l:sum(v).toString(),u:sum(V).toString(),al:obs?sum(g).toString():"0",au:obs?sum(G).toString():"0",exponent,hr,hc,mult:o.mult};
}
function calc(L){let O=addLS(augT(prep(L))),out=[];for(let i=0;i<O.length;i++){let r=intervalPart(O[i],i===0);out.push(r);if(i===0||L===8){} }return out}

// Replay in hosted JS or Node: calc(3), calc(4), calc(8).
