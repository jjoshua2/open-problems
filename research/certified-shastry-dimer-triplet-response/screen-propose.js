function propose(){
const pop=b=>{let n=0;while(b){b&=b-1;n++}return n};let out=[];
for(let [nx,ny]of [[2,2],[2,3],[2,4],[3,3]]){let pts=[],dimer=[],index=new Map;function add(x,y){let k=x+","+y;if(index.has(k))throw Error("duplicate");let i=pts.length;pts.push([x,y]);index.set(k,i);return i}
for(let a=0;a<nx;a++)for(let b=0;b<ny;b++){let x=a+b,y=a-b;if(x%2===0){dimer.push([add(x,y),add(x+1,y+1)])}else dimer.push([add(x+1,y),add(x,y+1)])}
let nn=[];for(let [i,[x,y]]of pts.entries())for(let [dx,dy]of [[1,0],[0,1]]){let j=index.get((x+dx)+","+(y+dy));if(j!==undefined)nn.push([i,j])}
let N=pts.length,states=[];for(let b=0;b<1<<N;b++)if(pop(b)===N/2)states.push(b);let id=new Int32Array(1<<N);id.fill(-1);for(let i=0;i<states.length;i++)id[states[i]]=i;let all=[...dimer,...nn],to=all.map(([i,j])=>Int32Array.from(states,b=>((b>>i&1)===(b>>j&1))?-1:id[b^(1<<i)^(1<<j)])),diagD=new Float64Array(states.length),diagN=new Float64Array(states.length);
for(let [k,b]of states.entries())for(let [e,[i,j]]of all.entries()){let val=(b>>i&1)===(b>>j&1)?.25:-.25;if(e<dimer.length)diagD[k]+=val;else diagN[k]+=val;}
// deterministic sign-even seed; Mz0 flip parity of even total spins; all zero seam local means.
let seed=123456789;const rng=()=>{seed=(1664525*seed+1013904223)>>>0;return(seed/4294967296-.5)};for(let g of [.7,.8]){let x=Float64Array.from(states,()=>rng());for(let [k,b]of states.entries())if(k<=id[((1<<N)-1)^b]){let l=id[((1<<N)-1)^b];let w=(x[k]+x[l])/2;x[k]=x[l]=w}
let shift=(dimer.length+g*nn.length)/4+1,steps=N>=18?180:260,n=states.length;
for(let s=0;s<steps;s++){let y=new Float64Array(n);for(let k=0;k<n;k++)y[k]=(shift-diagD[k]-g*diagN[k])*x[k];for(let e=0;e<all.length;e++){let h=e<dimer.length?.5:.5*g,ids=to[e];for(let k=0;k<n;k++){let l=ids[k];if(l>=0)y[l]-=h*x[k]}}let scale=0;for(let k=0;k<n;k++)scale=Math.max(scale,Math.abs(y[k]));for(let k=0;k<n;k++)x[k]=y[k]/scale}
let coeff=Array.from(x,v=>Math.round(v*1e9));for(let [k,b]of states.entries())if(k<=id[((1<<N)-1)^b]){let l=id[((1<<N)-1)^b];coeff[l]=coeff[k]}
let norm=0,E=0;for(let k=0;k<n;k++){let v=coeff[k];norm+=v*v;E+=v*v*(diagD[k]+g*diagN[k]);for(let e=0;e<all.length;e++){let l=to[e][k];if(l>=0)E+=v*coeff[l]*(e<dimer.length?.5:.5*g)}}
out.push({nx,ny,N,g,pts,dimer,nn,dim:n,coeff,screen:E/norm/N})
}}
return out;
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(propose(),null,2))
