function auditSquare(rows,sources){
const assert=(x,m)=>{if(!x)throw Error(m)}, pc=x=>{let k=0;for(;x;x&=x-1n)k++;return k},sgn=x=>x%2?-1:1;
function wedge(A,f,g){let seen=0n,z=1;for(let i of A){let b=1n<<BigInt(f[i]);z*=g[i]*sgn(pc(seen>>BigInt(f[i]+1)));seen|=b}return [seen,z]}
function ph(A,e){let w=(1n<<BigInt(e.length))-1n,z=1;for(let j=A.length-1;j>=0;j--){let i=A[j],b=1n<<BigInt(i);assert(w&b,"ph action");z*=e[i]*sgn(pc(w&(b-1n)));w^=b}return[w,z]}
function words(w,N){let A=[];for(let i=0;i<N;i++)if(w>>BigInt(i)&1n)A.push(i);return A}
let receipts=[];for(let author of rows.geometry){let {L,boundary}=author,N=L*L,p=N/2,e=Array.from({length:N},(_,i)=>sgn(i%L+Math.floor(i/L))),T=Array.from({length:N},()=>new Int8Array(N));
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let x=i%L,y=i/L|0,X=j%L,Y=j/L|0,dx=Math.abs(x-X),dy=Math.abs(y-Y);if(y===Y&&(dx===1||(boundary!=="O"&&dx===L-1)))T[i][j]=T[j][i]=1;if(x===X&&(dy===1||(boundary!=="O"&&dy===L-1)))T[i][j]=T[j][i]=boundary==="PA"&&dy===L-1?-1:1}
let edges=0,negative=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(T[i][j]){edges++;negative+=(T[i][j]<0);assert(e[i]===-e[j],"bipartite")}
let reached=new Set([0]);for(let i of reached)for(let j=0;j<N;j++)if(T[i][j])reached.add(j);
assert(reached.size===N&&edges===author.edges&&negative===author.negative,"graph");
let match=[];for(let x=0;x<L;x++)for(let y=0;y<L;y+=2){let i=y*L+x,j=i+L;assert(T[i][j]===1&&e[i]===-e[j],"alternate vertical matching");match.push([i,j])}
assert(new Set(match.flat()).size===N,"matching");
let sym=[];for(let a of author.syms){let f=[],g=[];for(let i=0;i<N;i++){let x=i%L,y=i/L|0,X=x,Y=y,z=1;switch(a.name){case"Tx":X=(x+1)%L;break;case"Ty":Y=(y+1)%L;z=boundary==="PA"&&y===L-1?-1:1;break;case"Rx":X=L-1-x;break;case"Ry":Y=L-1-y;break;case"swap":X=y;Y=x;break;case"C4":X=L-1-y;Y=x;break;default:throw Error("sym")}f.push(X+Y*L);g.push(z)}
let count=0;for(let i=0;i<N;i++)for(let j=0;j<N;j++){assert(T[i][j]===g[i]*g[j]*T[f[i]][f[j]],"sym covariance");count++}
let all=Array.from({length:N},(_,i)=>i),det=wedge(all,f,g)[1],sigma=e[f[0]]*e[0],rho=det*sigma**p;assert(all.every(i=>e[f[i]]===sigma*e[i])&&det===a.det&&rho===a.repulsivePhase,"phase");
let sets=[];if(N===16){for(let w=0n;w<1n<<16n;w++)if(pc(w)===p)sets.push(words(w,N))}else{let seed=0x5b42ca;for(let k=0;k<32;k++){let A=all.slice();for(let j=N-1;j>0;j--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let l=seed%(j+1);[A[l],A[j]]=[A[j],A[l]]}sets.push(A.slice(0,p).sort((a,b)=>a-b))}}
for(let A of sets){let [X,z]=wedge(A,f,g),[Y,s]=ph(words(X,N),e),[B,t]=ph(A,e),[Z,r]=wedge(words(B,N),f,g);assert(Y===Z&&z*s===rho*t*r,"literal annihilator intertwining")}
sym.push({name:a.name,det,sigma,rho,checks:count,ph:sets.length})}
let hor=1,vert=1;for(let x=0;x<L;x++)hor*=T[x][(x+1)%L];for(let y=0;y<L;y++)vert*=T[y*L][((y+1)%L)*L];if(boundary==="PA")assert(hor===1&&vert===-1,"flux");
let fr=author.frustration,occ=fr.initial.reduce((w,i)=>w|(1n<<BigInt(i)),0n),start=occ,prod=1;for(let [i,j]of fr.cycle){let a=1n<<BigInt(i),b=1n<<BigInt(j);assert(occ&a&&!(occ&b),"exchange occupancy");let w=occ^a;prod*= -T[i][j]*sgn(pc(occ&(a-1n))+pc(w&(b-1n)));occ=w|b}assert(start===occ&&prod===-1,"signed exchange");
let zeros=0;for(let x=0;x<L;x++)for(let y=0;y<L;y++)if((x+y)%L===L/2||(x-y+L)%L===L/2)zeros++;assert(zeros===2*L-2,"free shell");
receipts.push({L,boundary,N,p,edges,negative,connected:reached.size,alternateMatching:match,sym,holonomy:[hor,vert],exchange:prod,zeroShell:zeros})}
let labels=sources.map(s=>({id:s.id,label:s.boundary==="PA"?"twisted K0 axial+":s.U<0||s.L%4===0?"A1":"B1"}));return {receipts,labels}}

function verticalDimer(){let L=4,N=16,p=8,pc=x=>{let k=0;while(x){x&=x-1n;k++}return k},op=(w,i,creation)=>{let b=1n<<BigInt(i);if(!!(w&b)===creation)return null;return[w^b,pc(w&(b-1n))%2?-1:1]},eps=i=>(i%4+(i/4|0))%2?-1:1;let q=new Map([[0n,1]]);for(let x=0;x<L;x++)for(let y=0;y<L;y+=2){let a=x+y*L,b=a+L,t=new Map;for(let [w,v]of q)for(let [i,s] of [[a,eps(a)],[b,-eps(b)]]){let u=op(w,N+i,true),r=op(u[0],i,true);t.set(r[0],v*s*u[1]*r[1])}q=t}
let output=Array.from({length:4},()=>new Map),actions=[0,0,0,0];for(let [w,v]of q){if((w&65535n)!==(w>>16n)||v!==q.values().next().value)throw Error("PSD");for(let i=0;i<N;i++)for(let [j,[a,b,c,d,s]]of [[i+N,i,false,true,1],[i,i+N,false,true,1],[i+N,i,true,true,eps(i)],[i,i+N,false,false,eps(i)]].entries()){let u=op(w,a,c);if(!u)continue;let r=op(u[0],b,d);if(!r)continue;actions[j]++;let m=output[j];m.set(r[0],(m.get(r[0])||0)+s*v*u[1]*r[1])}}if(output.some(m=>[...m.values()].some(v=>v)))throw Error("ladder");return{terms:q.size,sign:q.values().next().value,actions,images:output.map(m=>m.size)}}
