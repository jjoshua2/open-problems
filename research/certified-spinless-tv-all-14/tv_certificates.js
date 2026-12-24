// Node.js. t=1, positive V, ordinary periodic spinless hopping. Exact integer residual and Temple checks.
"use strict";

function problem(shape,V100,a100=100,centered=false){
 const dims=shape==="chain"?[1,8]:[3,3], [R,C]=dims,M=R*C,den=600,edgeDen=shape==="chain"?7:6, D=(centered?2400:600)*edgeDen;
 const E=[];for(let r=0;r<R;r++)for(let c=0;c<C;c++)for(const [dr,dc] of [[0,1],[1,0]])if(r+dr<R&&c+dc<C)E.push([r*C+c,(r+dr)*C+c+dc]);
 const pop=x=>{let i=0;while(x){x&=x-1;i++;}return i;};
 const A=[];
 for(let n=0;n<=M;n++){
 const S=[];for(let s=0;s<1<<M;s++)if(pop(s)===n)S.push(s);
 const L=S.length,idx=new Map(S.map((s,i)=>[s,i])),q=new Float64Array(L*L);
 for(let i=0;i<L;i++){const s=S[i];for(const [p,r] of E){const x=(s>>p)&1,y=(s>>r)&1;if(centered)q[i*L+i]+=V100*6*(2*x-1)*(2*y-1);else if(x&&y)q[i*L+i]+=V100*6;if(x!==y){const j=idx.get(s^(1<<p)^(1<<r));q[i*L+j]-=a100*(centered?24:6)*(pop((s>>p+1)&((1<<(r-p-1))-1))%2?-1:1);}}}
 A.push([q,L]);
 }
 return {A,D,M,E};
}
function gram(q,L,f,R=0){
 const c=new Float64Array(L*L);
 for(let i=0;i<L;i++)for(let j=0;j<=i;j++){
 let x=q[i*L+j]-(i===j?f+R:0);
 for(let k=0;k<j;k++)x-=c[i*L+k]*c[j*L+k];
 if(i===j){if(!(x>0))return null;c[i*L+i]=Math.sqrt(x);}else c[i*L+j]=x/c[j*L+j];}
 return c;
}
function extremal(q,L){
 let lo=-30000,hi=Math.min(...Array.from({length:L},(_,i)=>q[i*L+i]))+1;
 while(hi-lo>1){const p=Math.floor((hi+lo)/2);if(gram(q,L,p))lo=p;else hi=p;}return lo-1;
}
function exact(q,L,b){
 const c=gram(q,L,b,.5), S=1000000n;if(!c)throw Error("float candidate");
 const g=Array.from(c,x=>BigInt(Math.round(x*Number(S))));let min=null;
 for(let i=0;i<L;i++){let row=0n;for(let j=0;j<L;j++){
 let d=(BigInt(q[i*L+j])-(i===j?BigInt(b):0n))*S*S;
 for(let k=0;k<=Math.min(i,j);k++)d-=g[i*L+k]*g[j*L+k];
 if(j===i)row+=d;else row-=d<0n?-d:d;
 }
 if(row<0n)throw Error("integer residual");if(min===null||row<min)min=row;
 }return String(min);
}
function muChoice(B,f){let mu=null,out=-Infinity;for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
 const a=(B[j]-B[i])/(j-i);const b=Math.min(...B.map((v,k)=>v-a*(k-f)));if(b>out){out=b;mu=[B[j]-B[i],j-i];}}
 return mu;
}
function freeIntervals(L,N,shape){
 const T=[];const root2=[1414213,1414214],S=1000000;
 const cos=L===4?[[S,S],[0,0],[-S,-S],[0,0]]:L===6?[[S,S],[500000,500000],[-500000,-500000],[-S,-S],[-500000,-500000],[500000,500000]]:L===8?[[S,S],[707106,707107],[0,0],[-707107,-707106],[-S,-S],[-707107,-707106],[0,0],[707106,707107]]:null;
 if(!cos)return null;
 for(const [l,h] of cos)for(const [j,k] of cos)T.push(-2*(h+k));
 T.sort((a,b)=>a-b);return T.slice(0,N).reduce((a,b)=>a+b,0);
}

const add=([a,b],[c,d])=>red(a*d+b*c,b*d), sub=([a,b],[c,d])=>red(a*d-b*c,b*d), mul=([a,b],[c,d])=>red(a*c,b*d),div=([a,b],[c,d])=>red(a*d,b*c);
function red(n,d){if(!d)throw Error("division");if(d<0n){n=-n;d=-d;}let t=n<0n?-n:n,k=d;while(k)[t,k]=[k,t%k];return[n/t,d/t];}
const fmt=r=>r[0]+"/"+r[1];
function det(a){if(a.length===1)return a[0][0];return a[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
function temple(L,N,V100){
 const C=L===4?[2,0,-2,0]:[2,1,-1,-2,-1,1], S=L*L, E=[],M=[];
 for(let i=0;i<S;i++){let x=i%L,y=(i/L)|0;E.push([i,y*L+(x+1)%L],[i,((y+1)%L)*L+x]);M.push([-C[x]-C[y],x,y]);}
 M.sort((a,b)=>a[0]-b[0]);
 const gap=M[N][0]-M[N-1][0];if(!gap)throw Error("open shell");const K=BigInt(M.slice(0,N).reduce((a,x)=>a+x[0],0));
 const P=Array.from({length:S},(_,i)=>Array.from({length:S},(_,j)=>BigInt(M.slice(0,N).reduce((s,[_,x,y])=>s+C[(x*(i%L-j%L)+L*L)%L]*C[(y*((i/L|0)-(j/L|0))+L*L)%L],0))));
 for(let i=0;i<S;i++)for(let j=0;j<S;j++)if(P[i][j]!==P[j][i]||P[i].reduce((s,v,k)=>s+v*P[k][j],0n)!==BigInt(4*S)*P[i][j])throw Error("projector");
 const denom=BigInt(4*S),pl=new Map();function ev(is){const q=[...new Set(is)].sort((a,b)=>a-b);const key=q.join(',');if(!pl.has(key))pl.set(key,det(q.map(i=>q.map(j=>P[i][j])))*denom**BigInt(4-q.length));return pl.get(key);}
 const mean=red(E.reduce((s,b)=>s+ev(b),0n),denom**4n), second=red(E.reduce((s,b)=>s+E.reduce((t,c)=>t+ev(b.concat(c)),0n),0n),denom**4n);
 const variance=sub(second,mul(mean,mean)); if(variance[0]<0n)throw Error("variance");
 const v=red(BigInt(V100),100n), shift=mul(mean,v), threshold=sub([BigInt(gap),1n],shift);
 if(threshold[0]<=0n)return {K:String(K),gap,mean:fmt(mean),variance:fmt(variance)};
 const Lo=add([K,1n],sub(shift,div(mul(mul(v,v),variance),threshold)));
 return {K:String(K),gap,mean:fmt(mean),variance:fmt(variance),Lo:fmt(Lo),per:fmt(div(Lo,[BigInt(S),1n])),decimal:Number(Lo[0])/Number(Lo[1])/S};
}

const cases=[
 {
  "id": "tV/chain_32_P_16_1",
  "L": 32,
  "N": 16,
  "V100": 100,
  "sha": "d4966b37d007ee2072dc81d6bea695d86b4df2df",
  "shape": "chain",
  "centered": true,
  "a100": 100,
  "B": [
   4198,
   -2665,
   -8434,
   -12308,
   -13649,
   -12308,
   -8434,
   -2665,
   4198
  ],
  "mu": [
   -6863,
   7
  ]
 },
 {
  "id": "tV/chain_32_P_16_2",
  "L": 32,
  "N": 16,
  "V100": 200,
  "sha": "305d72c1ab87cf456bbbe9f2e4f2a1ba2e31c5e4",
  "shape": "chain",
  "centered": true,
  "a100": 100,
  "B": [
   8398,
   -836,
   -8793,
   -14316,
   -16201,
   -14316,
   -8793,
   -836,
   8398
  ],
  "mu": [
   -9234,
   7
  ]
 },
 {
  "id": "tV/chain_32_P_16_4",
  "L": 32,
  "N": 16,
  "V100": 400,
  "sha": "f37e472ec3710b7a0df4db5289dcd733d1a6eaed",
  "shape": "chain",
  "centered": true,
  "a100": 100,
  "B": [
   16798,
   2796,
   -9698,
   -18984,
   -22136,
   -18984,
   -9698,
   2796,
   16798
  ],
  "mu": [
   -14002,
   7
  ]
 },
 {
  "id": "tV/square_16_P_5_0.01",
  "L": 4,
  "N": 5,
  "V100": 1,
  "sha": "f57f286262fed9dfb36ef9d8e45a1d994591843e",
  "shape": "square",
  "templeV": 1
 },
 {
  "id": "tV/square_16_P_5_0.1",
  "L": 4,
  "N": 5,
  "V100": 10,
  "sha": "a590330525aed5c1cca765c02d805bb005775fc2",
  "shape": "square",
  "templeV": 10
 },
 {
  "id": "tV/square_16_P_5_1",
  "L": 4,
  "N": 5,
  "V100": 100,
  "sha": "04e27fa90f45681a6c855fc8d03786eca392955c",
  "shape": "square",
  "templeV": 48
 },
 {
  "id": "tV/square_16_P_5_10",
  "L": 4,
  "N": 5,
  "V100": 1000,
  "sha": "d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c",
  "shape": "square",
  "centered": false,
  "a100": 100,
  "B": [
   -2,
   -1699,
   -2200,
   -2321,
   -629,
   -357,
   17415,
   34340,
   47763,
   71998
  ],
  "mu": [
   -121,
   1
  ]
 },
 {
  "id": "tV/square_36_P_13_0.01",
  "L": 6,
  "N": 13,
  "V100": 1,
  "sha": "0572c3d3cc99396eb8c8e9a4f685f5e47b2c54ea",
  "shape": "square",
  "templeV": 1
 },
 {
  "id": "tV/square_36_P_13_0.1",
  "L": 6,
  "N": 13,
  "V100": 10,
  "sha": "2ab81796d94c0d8c975be742a800fea9dc7d5f11",
  "shape": "square",
  "templeV": 10
 },
 {
  "id": "tV/square_36_P_13_1",
  "L": 6,
  "N": 13,
  "V100": 100,
  "sha": "17bd519728e14eca7ae6cf91fcd2ab32a85875ac",
  "shape": "square",
  "centered": false,
  "a100": 20,
  "B": [
   -2,
   -341,
   -456,
   -509,
   -234,
   -139,
   1582,
   3239,
   4709,
   7198
  ],
  "mu": [
   370,
   2
  ]
 },
 {
  "id": "tV/square_36_P_13_10",
  "L": 6,
  "N": 13,
  "V100": 1000,
  "sha": "a61c40adac5dc49c6039f785b8e5b1d619ed6b95",
  "shape": "square",
  "centered": false,
  "a100": 100,
  "B": [
   -2,
   -1699,
   -2200,
   -2321,
   -629,
   -357,
   17415,
   34340,
   47763,
   71998
  ],
  "mu": [
   1964,
   2
  ]
 },
 {
  "id": "tV/square_64_P_32_1",
  "L": 8,
  "N": 32,
  "V100": 100,
  "sha": "2919bbe903a11aeb476472fb01b064872364beb3",
  "shape": "square",
  "centered": true,
  "a100": 50,
  "B": [
   7198,
   -1,
   -4218,
   -8181,
   -10525,
   -10525,
   -8181,
   -4218,
   -1,
   7198
  ],
  "mu": [
   0,
   9
  ]
 },
 {
  "id": "tV/square_64_P_32_2",
  "L": 8,
  "N": 32,
  "V100": 200,
  "sha": "e2c4d7e68908aeef8d2e51fa43793d8177e270d7",
  "shape": "square",
  "centered": true,
  "a100": 100,
  "B": [
   14398,
   -2,
   -8435,
   -16361,
   -21048,
   -21048,
   -16361,
   -8435,
   -2,
   14398
  ],
  "mu": [
   0,
   9
  ]
 },
 {
  "id": "tV/square_64_P_32_4",
  "L": 8,
  "N": 32,
  "V100": 400,
  "sha": "fa442f26db8767646d0b715b2135086c819e6bff",
  "shape": "square",
  "centered": true,
  "a100": 100,
  "B": [
   28798,
   6085,
   -7155,
   -20791,
   -32681,
   -32681,
   -20791,
   -7155,
   6085,
   28798
  ],
  "mu": [
   0,
   9
  ]
 }
];
function coverage(C,S,L,M,E){
 const counts=new Map();for(let y=0;y<(C==="chain"?1:L);y++)for(let x=0;x<L;x++){
 const id=i=>C==="chain"?(x+i)%L:((y+Math.floor(i/3))%L)*L+(x+i%3)%L;
 if(new Set(Array.from({length:M},(_,i)=>id(i))).size!==M)throw Error("collision");
 for(const [i,j] of E){const z=[id(i),id(j)].sort((a,b)=>a-b).join(",");counts.set(z,(counts.get(z)||0)+1);}
 }
 if(counts.size!==(C==="chain"?S:2*S)||[...counts.values()].some(v=>v!==(C==="chain"?7:6)))throw Error("edge coverage");
}
for(const x of cases){
 const {id,shape,L,N,V100,templeV,centered,a100,B,mu}=x,S=shape==="chain"?L:L*L;
 if(templeV){if(templeV>V100)throw Error("monotonicity");const q=temple(L,N,templeV);if(!q.Lo)throw Error("Temple condition");console.log({id,...q});continue;}
 const {A,D,M,E}=problem(shape,V100,a100,centered);
 coverage(shape,S,L,M,E);const mins=A.map(([q,l],i)=>exact(q,l,B[i]));
 let bound=null;
 const cmp=([a,b],[c,d])=>a*d<c*b;
 for(let n=0;n<B.length;n++){
  const val=red(BigInt(B[n]*S*mu[1]-(n*S-M*N)*mu[0]),BigInt(S*mu[1]*D));
  if(!bound||cmp(val,bound))bound=val;
 }
 if(a100!==100){const K=freeIntervals(L,N,shape);if(K===null)throw Error("free floor");bound=add(bound,red(BigInt((100-a100)*K),BigInt(100000000*S)));}
 if(centered){const z=shape==="chain"?2:4;bound=add(bound,red(BigInt(V100*z*(4*N-S)),BigInt(800*S)));}
 console.log({id,per:fmt(bound),total:fmt(mul(bound,[BigInt(S),1n])),decimal:Number(bound[0])/Number(bound[1]),min:mins.sort((a,b)=>BigInt(a)<BigInt(b)?-1:1)[0]});
}
