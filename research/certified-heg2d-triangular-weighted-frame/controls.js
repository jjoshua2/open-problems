function controls(){let p=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],rows=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(p[i].reduce((s,x,k)=>s+x*p[j][k],0)!==(i===j?4:0))throw Error("char");
let frame=[[3,0],[0,3]],quartic=0;for(let x=-16;x<=16;x++)for(let y=-16;y<=16;y++){let lhs=16*x**4+2*(x**4+18*x*x*y*y+9*y**4),rhs=18*(x*x+y*y)**2;if(lhs!==rhs)throw Error("quartic");quartic++}
let aliases=[];for(let n of [16,91,169]){let a=Math.floor(n/4),r=n%4,counts=Array.from({length:4},(_,i)=>a+(i<r?1:0));let oddNum=4*counts.reduce((s,x)=>s+x*x,0)-n*n;let char=[1,2,3].map(j=>counts.reduce((s,x,i)=>s+x*p[i][j],0));if(char.reduce((s,x)=>s+x*x,0)!==oddNum)throw Error("parseval");aliases.push({n,counts,evenQ:"1/1",balancedOddQ:oddNum+"/"+(3*n*n),singleOddQ:"1/1"})}return{frameTwice:frame,quarticControls:quartic,aliases}}

console.log(JSON.stringify(controls(),null,2));
