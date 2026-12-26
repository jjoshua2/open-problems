function propose(){
function basis(nx,ny,cap){let n=nx*ny,states=[],a=[];function rec(i,left){if(i===n){if(left===0)states.push(a.slice());return}for(let k=Math.max(0,left-cap*(n-i-1));k<=Math.min(cap,left);k++){a.push(k);rec(i+1,left-k);a.pop()}}rec(0,n);let key=a=>a.reduce((s,v,i)=>s+v*4**i,0),index=new Map(states.map((x,i)=>[key(x),i])),edges=[];for(let x=0;x<nx;x++)for(let y=0;y<ny;y++){let i=x*ny+y;if(x+1<nx)edges.push([i,i+ny]);if(y+1<ny)edges.push([i,i+1])}let from=[],to=[],amp=[],D=states.map(a=>a.reduce((s,x)=>s+x*(x-1)/2,0)),fac=states.map(a=>a.reduce((s,x)=>s*([1,1,2,6][x]),1));
for(let[i,a]of states.entries())for(let [j,k]of edges.flatMap(([i,j])=>[[i,j],[j,i]]))if(a[k]>0&&a[j]<cap){let b=a.slice();b[k]--;b[j]++;from.push(i);to.push(index.get(key(b)));amp.push(Math.sqrt(a[k]*(a[j]+1)))}
return{states,from:Int32Array.from(from),to:Int32Array.from(to),amp:Float64Array.from(amp),D,fac,edges}}
let output=[];for(let [nx,ny]of [[2,2],[2,3],[2,4],[3,3]]){let cap=3,data=basis(nx,ny,cap),N=data.states.length,dim=nx*ny,all=data.states.findIndex(a=>a.every(x=>x===1));for(let U of [8.5,16,16.8,17,20]){let x=new Float64Array(N);x[all]=1;let shift=U*Math.max(...data.D)+4*dim,steps=nx===3?160:260;
for(let j=0;j<steps;j++){let y=new Float64Array(N);for(let k=0;k<N;k++)y[k]=(shift-U*data.D[k])*x[k];for(let k=0;k<data.from.length;k++)y[data.to[k]]+=data.amp[k]*x[data.from[k]];let m=Math.max(...y);for(let k=0;k<N;k++)x[k]=y[k]/m}
let coeff=data.states.map((a,i)=>String(Math.round(x[i]*1e11/Math.sqrt(data.fac[i]))));output.push({nx,ny,U,cap,steps,dim:N,coeff});}}
return output;
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(propose(),null,2))
