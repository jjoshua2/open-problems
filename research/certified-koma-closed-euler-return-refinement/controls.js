
function controls(){
const dirs=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],out=[];
for(let L of [4,14]){
let n=L**3,key=(x,y,z)=>(x*L+y)*L+z,xyz=i=>[Math.floor(i/(L*L)),Math.floor(i/L)%L,i%L],nbr=Array.from({length:n},(_,i)=>{let a=xyz(i);return dirs.map(d=>key(...a.map((v,j)=>(v+d[j]+L)%L)))});
let v=Array(n).fill(0n);v[0]=1n;let ret=[1];for(let i=1;i<=12;i++){let w=Array(n).fill(0n);for(let j=0;j<n;j++)for(let k of nbr[j])w[k]+=v[j];v=w;ret.push(Number(v[0]));if(i%2===1&&v[0]!==0n)throw Error("bipartite")}
let seen=new Set,walks=0,parents=0,maxRootSlack=Infinity,maxChildSlack=Infinity;
function dfs(j,m){let v=seen.size,external=0;for(let x of seen)for(let y of nbr[x])if(!seen.has(y))external++;if(external>4*v+2)throw Error("slots");walks++;maxRootSlack=Math.min(maxRootSlack,4*v+2-external);for(let y of nbr[0])if(!seen.has(y)){parents++;if(external-1>4*v+1)throw Error("child");maxChildSlack=Math.min(maxChildSlack,4*v+1-(external-1))}if(m===5)return;for(let k of nbr[j]){let old=seen.has(k);seen.add(k);dfs(k,m+1);if(!old)seen.delete(k)}}
seen.add(0);dfs(0,0);out.push({L,ret,walks,parents,minRootSlack:maxRootSlack,minChildSlack:maxChildSlack});
}return out}

// Call controls().
