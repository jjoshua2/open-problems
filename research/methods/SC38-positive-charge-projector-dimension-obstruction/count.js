function count(){
const shell=s=>{let a=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(x*x+y*y+z*z===s)a.push([x,y,z]);return a;};
let F=shell(2),P=shell(3),F0=[...shell(0),...shell(1),...F];
function subsets(V){let A=Array.from({length:V.length+1},()=>new Map);for(let m=0;m<1<<V.length;m++){let c=0,x=0,y=0,z=0;for(let i=0;i<V.length;i++)if(m&(1<<i)){c++;x+=V[i][0];y+=V[i][1];z+=V[i][2];}let k=[x,y,z].join(',');A[c].set(k,(A[c].get(k)||0n)+1n);}return A;}
let A=subsets(F),B=subsets(P),hist=[];for(let r=0;r<=8;r++){let D=new Map;for(let [x,a] of A[r])for(let [y,b] of B[r]){let X=x.split(',').map(Number),Y=y.split(',').map(Number),k=Y.map((v,i)=>v-X[i]).join(',');D.set(k,(D.get(k)||0n)+a*b);}hist.push(D);}
let rank=Array(17).fill(0n),all=0n;for(let a=0;a<=8;a++)for(let b=0;b<=8;b++)for(let [p,x] of hist[a]){let k=p.split(',').map(Number).map(x=>-x).join(',');rank[a+b]+=x*(hist[b].get(k)||0n);}
let modes=0;for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(x||y||z)modes++;
let cumulative=0n,rows=rank.map((x,r)=>{cumulative+=x;return {r,count:String(x),cumulative:String(cumulative),minD_signpaired:String((cumulative+BigInt(modes/2))/(BigInt(modes/2)+1n))}});
return {F:F.length,P:P.length,F0:F0.length,modes,rows,oneSpecies:hist.map(x=>String([...x.values()].reduce((a,b)=>a+b,0n)))};
}