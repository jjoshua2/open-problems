function check(s){
let a=s.ax===-1?2:s.phi??0,b=s.ay===-1?2:s.psi??0,sh=s.s??0,mod=x=>(x%4+4)%4;
 // quarter phases refer to row current H coefficient: one-particle shift creation phase exp(-i pi/2 a)
let T=(i,dir,sign=1)=>{let x=i%4,y=Math.floor(i/4);
if(dir===0){if(sign===1)return [mod(x+1)+4*y,x===3?mod(-a):0];return [mod(x-1)+4*y,x===0?a:0]}
if(sign===1)return y<3?[x+4*(y+1),0]:[mod(x+sh),mod(-b-(x+sh>=4?a:0))];
return y>0?[x+4*(y-1),0]:[mod(x-sh)+12,mod(b+(x<sh?a:0))]}
function shift(i,dx,dy){let ph=0;for(let [d,k]of [[0,dx],[1,dy]])for(let j=0;j<Math.abs(k);j++){let [u,p]=T(i,d,Math.sign(k));i=u;ph=mod(ph+p)}return [i,ph]}
let geometry=0,comm=0;for(let i=0;i<16;i++){let [x,p]=T(i,0),[y,q]=T(x,1),[z,r]=T(i,1),[w,t]=T(z,0);if(y!==w||mod(p+q)!==mod(r+t))throw Error("commute");comm++;
for(let dx=-3;dx<=3;dx++)for(let dy=-3;dy<=3;dy++){let X=i%4+dx,Y=Math.floor(i/4)+dy;if(X<0||X>=4||Y<0||Y>=4)continue;let [j,p]=shift(i,dx,dy);if(j!==X+4*Y||p)throw Error("interior");geometry++}}
let target=new Set;for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++)target.add(shift(0,dx,dy)[0]);if(target.size!==16)throw Error("transitive");
let edges=[];for(let i=0;i<16;i++)for(let d=0;d<2;d++){let [j,p]=T(i,d);edges.push([i,j,p])}if(new Set(edges.map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(','))).size!==32)throw Error("edge alias");
let pop=m=>{let n=0;while(m){n++;m&=m-1}return n},masks=[],index=new Map;for(let m=0;m<65536;m++)if(pop(m)===8){index.set(m,masks.length);masks.push(m)}
let Q=s.q??s.Q,R=s.R??Q.map(()=>0);if(Q.length!==masks.length||R.length!==Q.length)throw Error("rank");
let N=0n,I=0n,K=0n,im=0n,directed=0;for(let k=0;k<masks.length;k++){let m=masks[k],a0=BigInt(Q[k]),b0=BigInt(R[k]),n=a0*a0+b0*b0;N+=n;for(let [i,j,p]of edges){if((m>>i)&(m>>j)&1)I+=n;for(let [u,v,ph]of [[i,j,p],[j,i,mod(-p)]])if((m>>u&1)&&!(m>>v&1)){let mi=m^(1<<u),sign=(-1)**(pop(m&((1<<u)-1))+pop(mi&((1<<v)-1))),t=index.get(mi|(1<<v)),c=BigInt(Q[t]),d=BigInt(R[t]),x=BigInt([1,0,-1,0][ph])*a0-BigInt([0,1,0,-1][ph])*b0,y=BigInt([1,0,-1,0][ph])*b0+BigInt([0,1,0,-1][ph])*a0;K-=BigInt(sign)*(c*x+d*y);im-=BigInt(sign)*(c*y-d*x);directed++}}}
if(im)throw Error("imag");let H=K+2n*I;if([N,K,I,H].map(String).join()!==[s.N,s.K,s.I,s.H].join())throw Error("exact");let den=16n*N,up=H*10n**12n/den;let center=-1871359791545498n,sigma=9320000000000n,mcDen=100000000000000n*64n; // raw decimal total center −18.71359791545498, sigma .0932 
let one=H*mcDen<(center-sigma)*den,two=H*mcDen<(center-2n*sigma)*den;
return {label:s.label,N:String(N),K:String(K),I:String(I),H:String(H),Eup12:String(up),directed,geometry,comm,edgeCount:edges.length,oneSigmaObstruction:one,twoSigmaObstruction:two}
}