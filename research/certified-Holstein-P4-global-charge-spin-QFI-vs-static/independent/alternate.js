function replay(q,ground,stat,author){
const fact=[1n];for(let n=1;n<=11;n++)fact.push(fact[n-1]*BigInt(n));
const bits=x=>{let s=0;for(let i=0;i<8;i++)s+=x>>i&1;return s};
const es=Array.from({length:256},(_,x)=>x).filter(x=>bits(x&15)===2&&bits(x>>4)===2).sort((a,b)=>(a&15)-(b&15)||(a>>4)-(b>>4));
const key=(x,p)=>x+256*(p[0]+12*p[1]+144*p[2]);
let blocks=Array.from({length:4},()=>[]),maps=Array.from({length:4},()=>new Map);
for(let a=0;a<=11;a++)for(let b=0;b<=11-a;b++)for(let c=0;c<=11-a-b;c++){
let p=[a,b,c],r=a+b+c;for(let x of es){let k=a+2*b+3*c,T=0;for(let j=0;j<8;j++)if(x>>j&1){k+=j%4;T+=[-2,0,2,0][j%4]}k%=4;blocks[k].push({x,p,r,T,w:fact[11]/(fact[a]*fact[b]*fact[c])})}}
for(let k=0;k<4;k++){blocks[k].sort((u,v)=>u.r-v.r||u.p[0]-v.p[0]||u.p[1]-v.p[1]||(u.x&15)-(v.x&15)||(u.x>>4)-(v.x>>4));blocks[k].forEach((s,i)=>maps[k].set(key(s.x,s.p),i))}
const move=(x,i,j)=>{if(!(x>>i&1)||(x>>j&1))return null;let y=x^(1<<i),sgn=(bits(x&((1<<i)-1))+bits(y&((1<<j)-1)))%2?-1n:1n;return [y|(1<<j),sgn]};
let Q=q.map(BigInt),H=blocks[0].map(()=>0n),L=0;
for(let [i,v]of Q.entries()){let s=blocks[0][i];H[i]+=BigInt(s.T+4*s.r-4)*v;
for(let j=0;j<8;j++)for(let h=1;h<=3;h++)for(let direction of [-1,1]){let y=move(s.x,j,(j&4)|((j%4+4-direction*h)%4));if(!y)continue;let p=s.p.slice();p[h-1]+=direction;if(p[h-1]<0)continue;let idx=maps[0].get(key(y[0],p));if(idx===undefined)throw Error("H");H[idx]-=y[1]*v*BigInt(direction===1?p[h-1]:1);L++}}
let N=0n,E=0n,HH=0n,leak=0n;for(let [i,s]of blocks[0].entries()){let v=Q[i]||0n;N+=s.w*v*v;E+=s.w*v*H[i];HH+=s.w*H[i]*H[i];if(s.r===11)leak+=s.w*H[i]*H[i]}
let V=N*HH-E*E,pr={Z:N,H:E,K:HH,leak,V};for(let [k,v]of Object.entries(pr))if(String(v)!==ground[k])throw Error(k);if(L!==36480)throw Error("links");
// sqrt variance over pole-mu, in common integer arithmetic
const delta=8725963499838n,ds=10n**15n,beta=-10150n;let gapN=beta*N-1000n*E;if(gapN<=0n||delta*delta*gapN*gapN<V*1000000n*ds*ds)throw Error("fidelity");if((delta-1n)**2n*gapN*gapN>=V*1000000n*ds*ds)throw Error("not tight");
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),D=10n**30n,e=16n*delta*ds;
let rows=[];for(let spin of [false,true]){let row=[];for(let k=0;k<4;k++){let out=blocks[k].map(()=>0n),count=0;
if(k){for(let [i,v]of Q.entries()){let s=blocks[0][i];for(let src=0;src<8;src++){let dst=(src&4)|((src+k)%4),y=move(s.x,src,dst);if(!y)continue;let j=maps[k].get(key(y[0],s.p));if(j===undefined)throw Error("O");out[j]+=y[1]*v*(spin&&src>=4?-1n:1n);count++}}}
let W=out.reduce((a,v,i)=>a+v*v*blocks[k][i].w,0n);let states=blocks[k].filter(x=>x.r<=10).length,lo=k?fl(W*D,N)-e:0n,hi=k?ce(W*D,N)+e:0n;if(lo<0n)lo=0n;if(hi>16n*D)hi=16n*D;
let a=author.rows[+spin].list[k];if(k===2&&W!==11n*BigInt(stat.rows[+spin].N[0][0]))throw Error("prior W");if(a.W!==String(W)||a.states!==states||a.links!==count||a.weight.join(",")!==[lo,hi].join(",")||a.QFI.join(",")!==[4n*lo,4n*hi].join(","))throw Error("author mode");
row.push({k,states,count,W:String(W),weight:[lo,hi].map(String),QFI:[4n*lo,4n*hi].map(String)})}
if(row[1].W!==row[3].W||BigInt(row[2].QFI[0])<=BigInt(row[1].QFI[1]))throw Error("maximum");rows.push(row)}
let c=rows[0][2].QFI.map(BigInt),s=rows[1][2].QFI.map(BigInt),ratio=[fl(c[0]*D,s[1]),ce(c[1]*D,s[0])],statLower=1705146667710935n*10n**16n,inverse=fl(statLower*D,ratio[1]);
if(author.ratio.join(",")!==ratio.join(",")||author.inverseGapAverageContrastLower!==String(inverse))throw Error("ratio");
return {N:String(N),E:String(E),HH:String(HH),leak:String(leak),V:String(V),L,delta:String(delta),gapN:String(gapN),rows,ratio:ratio.map(String),inverse:String(inverse)};
}
function outwardStatic(cert,ratio){const D=10n**30n,p=x=>x.split("/").map(BigInt),[a,b]=p(cert.rows[0].rank2.lower),[c,d]=p(cert.rows[1].pol.up),[n,m]=p(cert.ratio);if(a*d*m!==b*c*n)throw Error("static ratio provenance");return {staticExactFloor:String(n*D/m),correctedInverse:String(n*D*D/(m*BigInt(ratio[1]))),strictTwofold:BigInt(ratio[0])>=2n*D,strictStaticContrast:n*D>m*BigInt(ratio[1])}}