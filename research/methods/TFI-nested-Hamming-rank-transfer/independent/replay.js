function tileFrontier(L, hole=-1) {
const C=1<<L; let p=Array(C).fill(0n),g=p.slice(); p[0]=1n;
for(let j=0;j<L*L;j++){
 let next=Array(C).fill(0n), moment=next.slice(), x=j%L,y=(j-x)/L;
 for(let mask=0;mask<C;mask++) if(p[mask]){
  for(let v=0;v<2;v++){
   let mut=(mask&~(1<<x))|(v<<x),w=1n,a=0;
   for(let [nb,z] of [[x>0?j-1:-1,x?((mask>>(x-1))&1):0],[y>0?j-L:-1,(mask>>x)&1]]) if(nb>=0){
    let align=(z===v); a+=Number(align); w *= (j===hole||nb===hole)?72n:(align?81n:64n);
   }
   next[mut]+=p[mask]*w;
   moment[mut]+=(g[mask]+BigInt(a)*p[mask])*w;
  }
 }
 p=next;g=moment;
}
return [p.reduce((a,b)=>a+b,0n),g.reduce((a,b)=>a+b,0n)];
}
function tileLiteral(L,hole=-1){let Z=0n,G=0n;for(let mask=0;mask<(1<<(L*L));mask++){let w=1n,a=0;for(let j=0;j<L*L;j++){let x=j%L,y=(j-x)/L;for(let i of [x>0?j-1:-1,y>0?j-L:-1])if(i>=0){let eq=(((mask>>i)^(mask>>j))&1)===0; a+=+eq;w*=hole===i||hole===j?72n:eq?81n:64n;}}Z+=w;G+=BigInt(a)*w;}return [Z,G]}

function graph(L){let N=L*L,edges=[],adj=Array.from({length:N},()=>[]);for(let y=0;y<L;y++)for(let x=0;x<L;x++){let v=y*L+x;for(let w of [x+1<L?v+1:-1,y+1<L?v+L:-1])if(w>=0){edges.push([v,w]);adj[v].push(w);adj[w].push(v)}}return {N,edges,adj,B:edges.length}}
function mbar(r){let z=0;while(z*z<4*r)z++;return 2*r-z}
function maxRowBound(B,r,kind){let m=mbar(r),a=B*mbar(r+2),b=B*(m+1)+4*(4*r-2*m);if(kind==="coarse")return a;if(kind==="primary"&&r===2)return Math.min(a,b,2*B+4);return Math.min(a,b)}
function literalGrid(L){let {N,edges,adj,B}=graph(L),M=1<<N,e=edges.map(([i,j])=>(1<<i)|(1<<j)),internal=new Uint8Array(M),rank=new Uint8Array(M),same=new Uint8Array(M),mMax=Array(N+1).fill(0),sMax=mMax.slice(),sumMax=Array(N-1).fill(0),count=0;
for(let S=0;S<M;S++){if(S)rank[S]=rank[S>>>1]+(S&1);let r=rank[S],a=0,b=0;for(let t of e){let j=S&t;if(j===t)a++;else if(j!==0)b++;count++;}internal[S]=a;same[S]=b;mMax[r]=Math.max(mMax[r],a);sMax[r]=Math.max(sMax[r],b);if(a>mbar(r)||b>4*r)throw Error("shape");}
for(let S=0;S<M;S++){let r=rank[S],m=internal[S];if(r+2>N)continue;let sum=0;for(let t of e)if((t&S)===0)sum+=internal[t|S];let ds=2*m+same[S],cross=0;for(let i=0;i<N;i++)if(!(S>>i&1)){let a=adj[i].filter(j=>S>>j&1).length;cross+=a*(adj[i].length-a)}
if(sum!==(B-ds+m)*(m+1)+cross||sum>maxRowBound(B,r,"primary"))throw Error("row");sumMax[r]=Math.max(sumMax[r],sum);}
return {L,N,B,cnt:count,m:mMax,same:sMax,sums:sumMax}}
function rank2Grid(L){let {N,B,adj}=graph(L),best=-1,bestPair=[],controls=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let m=Number(adj[i].includes(j)),d=adj[i].length+adj[j].length,a=new Map();for(let x of adj[i].concat(adj[j]))if(x!==i&&x!==j)a.set(x,(a.get(x)||0)+1);let c=0;for(let [x,v] of a)c+=v*(adj[x].length-v);let z=(B-d+m)*(m+1)+c;if(z>best){best=z;bestPair=[i,j]}controls++}
if(best!==2*B+4)throw Error("rank2");return {L,N,B,r2max:best,maS:bestPair,controls}}

function gcd(a,b){while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a}
const S=10n**12n;
const cases=[["O441h4 tile",21,8,-1812433242689721n],["O144h4",12,8,-593301773275613n],["O121h4",11,8,-498571204194602n],["O121h3.5",11,7,-440510254256853n],["O64h3",8,6,-202492375512896n],["O144h2.5",12,5,-391188279325350n]];
function schur(X,k,h2,B,kind){
 if(X<=0n)return false;
 let n=X,d=1n;
 for(let r=2;r<=k;r+=2){let a=X+BigInt((h2-4)*r)*S,c=BigInt(maxRowBound(B,r-2,kind))*S*S;
  let n2=a*n-c*d,d2=n;if(n2<=0n)return false;
  let G=gcd(n2,d2);n=n2/G;d=d2/G;
 }return true;
}
function cuts(kind){let result=[];for(let [name,L,h2,U]of cases){let N=L*L,B=2*L*(L-1),delta=-BigInt(N*h2)*S/2n-U,rows=[];
for(let k=0;k+2<=N;k+=2){let X=0n;if(k){if(!schur(delta-1n,k,h2,B,kind))break;let a=0n,b=delta-1n;while(b-a>1n){let m=(a+b)/2n;if(schur(m,k,h2,B,kind))b=m;else a=m}X=b;if(!schur(X,k,h2,B,kind)||schur(X-1n,k,h2,B,kind))throw Error("gate");}
 let G=delta-X,C=BigInt(maxRowBound(B,k,kind))*S*S;rows.push({k,x:String(X),g:String(G),B2:String(C/(S*S)),n:C,d:C+G*G});
}
let pn=1n,pd=1n;for(let i=rows.length-1;i>=0;i--){let a=rows[i];pn*=a.n;pd*=a.d;a.p1=Number((a.n*S+a.d-1n)/a.d)/Number(S);a.pnest=Number((pn*S+pd-1n)/pd)/Number(S);delete a.n;delete a.d;if(kind==="coarse")delete a.B2;}
result.push({name,N,B:String(B),delta:String(delta),rows})}
return result}

for(let n=2;n<=3;n++)for(let j=-1;j<n*n;j++) {
 let a=tileFrontier(n,j),b=tileLiteral(n,j);
 if(a[0]!==b[0]||a[1]!==b[1])throw Error("literal transfer");
}
let [Z,G]=tileFrontier(7),holes=Array.from({length:49},(_,i)=>tileFrontier(7,i)[0]),X=holes.reduce((a,b)=>a+b,0n),H=84n*Z-2n*G-4n*X,U441=9n*H*10n**12n/Z;
if(U441!==-1812433242689721n||(-196n*Z-H)*1000n<=109n*49n*Z)throw Error("tile");
if(109n*20n*2048n-50n*20n*2048n-1439n*1000n-20n*20n*2048n<=0n||1875n*10n>=2131n*9n)throw Error("volume");
console.log(JSON.stringify({tile:{Z:String(Z),G:String(G),X:String(X),H:String(H),U:String(U441),holeValues:holes.map(String)},literal:[3,4].map(literalGrid),rank2:[8,11,12,21].map(rank2Grid),primary:cuts("primary"),coarse:cuts("coarse"),middle:cuts("middle")},null,2));