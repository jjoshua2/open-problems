function alternative(L,W,nn,diag){
const n=L*W,D=1<<n,m=n/2,pc=x=>{let z=0;while(x){x&=x-1;z++}return z},E=[],A=Array.from({length:n},()=>Array(n).fill(0));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let x=i%L,y=(i/L)|0,X=j%L,Y=(j/L)|0,dx=Math.abs(x-X),dy=Math.abs(y-Y),kind=dx+dy===1?0:dx===1&&dy===1?1:-1;if(kind<0)continue;E.push([i,j,kind]);let w=kind?diag:nn,s=w*((kind?x:x+y)%2?-1:1);A[i][j]=s;A[j][i]=-s}
const amps=new Map;let ryserTerms=0;for(let u=0;u<D;u++)if(pc(u)===m){let X=[],Y=[];for(let i=0;i<n;i++)((u>>i)&1?X:Y).push(i);let v=0;
for(let q=1;q<(1<<m);q++){let prod=1;for(let x of X){let z=0;for(let j=0;j<m;j++)if((q>>j)&1)z+=A[x][Y[j]];prod*=z;if(!Number.isSafeInteger(prod))throw Error("prod")}v+=((m-pc(q))%2?-1:1)*prod;if(!Number.isSafeInteger(v))throw Error("sum");ryserTerms++}if(v)amps.set(u,BigInt(v))}
let Z=0n,H=[0n,0n];for(let[u,v]of amps){Z+=v*v;for(let[i,j,k]of E){let w=u;if(((u>>i)^(u>>j))&1)w^=(1<<i)^(1<<j);H[k]+=2n*v*(amps.get(w)||0n)-v*v}}
let match=[];function enumM(R,pairs){if(!R){match.push(pairs);return}let i=31-Math.clz32(R);for(let j=0;j<i;j++)if((R>>j)&1&&A[i][j])enumM(R^(1<<i)^(1<<j),pairs.concat([[i,j,A[i][j]]]))}enumM(D-1,[]);
let LZ=0n,LH=[0n,0n],negative=0,positive=0,pairEdges=0,nonzero=0,cycleHist={};
for(let p of match)for(let q of match){const P=Array(n).fill(-1),Q=Array(n).fill(-1);for(let [i,j]of p){P[i]=j;P[j]=i}for(let [i,j]of q){Q[i]=j;Q[j]=i}let seen=Array(n).fill(-1),colors=Array(n).fill(0),loops=0;
for(let i=0;i<n;i++)if(seen[i]<0){let a=i,t=0;do{if(seen[a]>=0)throw Error("double");seen[a]=loops;colors[a]=t%2;a=t%2?Q[a]:P[a];t++}while(a!==i);if(t%2)throw Error("odd");loops++}
let v=1n<<BigInt(loops);for(let[i,j,w]of p.concat(q))v*=BigInt(colors[i]?w:-w);if(v<0n)negative++;else positive++;LZ+=v;cycleHist[loops]=(cycleHist[loops]||0)+1;for(let[i,j,k]of E){pairEdges++;if(seen[i]===seen[j]){nonzero++;LH[k]+=BigInt(colors[i]===colors[j]?3:-3)*v}}
}
if(LZ!==Z||LH.some((x,k)=>x!==H[k]))throw Error("loop energy");
return {L,W,nn,diag,Z:String(Z),H:H.map(String),support:amps.size,matchings:match.length,loop:{negative,positive,pairEdges,nonzero,cycleHist},ryserTerms}
}