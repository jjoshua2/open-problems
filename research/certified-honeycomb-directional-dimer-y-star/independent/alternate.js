function independent(){
const ck=(x,m)=>{if(!x)throw Error(m||"check")}, hist=()=>new Map(),add=(map,key,n=1)=>map.set(key,(map.get(key)||0)+n);
function counts(L){let n=2*L*L,edges=[hist(),hist(),hist()],adj=Array.from({length:n},()=>[]),id=(x,y,s)=>2*((x+L)%L*L+(y+L)%L)+s,key=(i,j)=>i<j?i+":"+j:j+":"+i;for(let x=0;x<L;x++)for(let y=0;y<L;y++){let a=id(x,y,0),v=[id(x,y,1),id(x-1,y,1),id(x,y-1,1)];for(let c=0;c<3;c++){add(edges[c],key(a,v[c]));adj[a][c]=v[c];adj[v[c]][c]=a}}
let outer=hist(),yNN=hist(),yNNN=hist(),yc=[hist(),hist()],chain=[hist(),hist()],star=hist();
for(let a=0;a<n;a++){for(let c=0;c<3;c++)for(let d=c+1;d<3;d++)add(outer,key(adj[a][c],adj[a][d]));const ys=[a,...adj[a]];ck(new Set(ys.flatMap(i=>[i,...adj[i]])).size===10);for(let j of ys){add(star,j);for(let c=0;c<3;c++){add(yNN,key(j,adj[j][c]));if(c<2)add(yc[c],key(j,adj[j][c]));for(let d=c+1;d<3;d++)add(yNNN,key(adj[j][c],adj[j][d]))}}if(a%2===0){let q=a,u=[a];for(let k=0;k<10;k++){let b=adj[q][k%2];add(chain[k%2],key(q,b));q=b;u.push(q)}ck(new Set(u).size===11)}}
ck(outer.size===3*n&&[...outer.values()].every(x=>x===1));ck(star.size===n&&[...star.values()].every(x=>x===4));for(let e of edges)ck(e.size===n/2&&[...e.keys()].every(k=>yNN.get(k)===8));ck(yNN.size===3*n/2);ck(yNNN.size===3*n&&[...outer.keys()].every(k=>yNNN.get(k)===4));for(let c=0;c<2;c++)ck(yc[c].size===n/2&&chain[c].size===n/2&&[...edges[c].keys()].every(k=>yc[c].get(k)===8&&chain[c].get(k)===5));return {L,n,NN:yNN.size,NNN:yNNN.size}}
function cert(n,r,terms,diag,reserve){let states=[];for(let x=(1<<n)-1;x>=0;x--){let p=0,s=x;while(s){s&=s-1;p++}if(p===r)states.push(x)}let pos=new Map(states.map((s,i)=>[s,i])),N=states.length,A=Array.from({length:N},()=>new Int32Array(N));
for(let i=0;i<N;i++){let s=states[i];A[i][i]=diag;for(let [u,v,w] of terms){let t=s;if(((s>>u)&1)!==((s>>v)&1))t^=(1<<u)|(1<<v);A[pos.get(t)][i]+=2*w;A[i][i]-=w}}
let C=Array.from({length:N},()=>new Float64Array(N));for(let i=0;i<N;i++)for(let j=0;j<=i;j++){let x=A[i][j]/2000-(i===j?reserve:0);for(let k=0;k<j;k++)x-=C[i][k]*C[j][k];if(i===j){ck(x>0,"proposal");C[i][j]=Math.sqrt(x)}else C[i][j]=x/C[j][j]}
let scale=1n<<28n,R=C.map((a,i)=>Array.from(a.slice(0,i+1),x=>BigInt(Math.round(x*Number(scale))))),marg=Array(N).fill(0n);for(let i=0;i<N;i++)for(let j=0;j<=i;j++){ck(A[i][j]===A[j][i]);let gram=0n;for(let k=0;k<=j;k++)gram+=R[i][k]*R[j][k];let v=BigInt(A[i][j])*scale*scale-2000n*gram;if(i===j)marg[i]+=v;else{let u=v<0n?-v:v;marg[i]-=u;marg[j]-=u}}
let min=marg.reduce((a,b)=>a<b?a:b);ck(min>0n);return {dim:N,margin:min.toString()}}
let Y=[],nn=[[1,2,3],[0,4,5],[6,0,7],[8,9,0]];for(let c=0;c<4;c++){for(let j=0;j<3;j++){Y.push([c,nn[c][j],[550,-50,250][j]]);for(let k=j+1;k<3;k++)Y.push([nn[c][j],nn[c][k],125])}}
let chain=Array.from({length:10},(_,i)=>[i,i+1,i%2?-500:500]);
return {geometry:[7,9,11].map(counts),Y:cert(10,5,Y,7311,.00009),chain:cert(11,6,chain,8335,.000015)};
}
console.log(JSON.stringify(independent()));