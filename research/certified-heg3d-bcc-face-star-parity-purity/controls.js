function controls(){const u=[[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]],M=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>u.reduce((s,x)=>s+x[i]*x[j],0)));if(JSON.stringify(M)!==JSON.stringify([[4,0,0],[0,4,0],[0,0,4]]))throw Error("frame");
let quartic=0;for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++){let a=[x,y,z],v=u.reduce((s,w)=>s+w.reduce((t,p,i)=>t+p*a[i],0)**4,0),R=x*x+y*y+z*z;if(3*v>16*R*R)throw Error("quartic");quartic++}
let chars=Array.from({length:4},(_,c)=>{let x=c&1,y=c>>1;return[1,(-1)**(x+y),(-1)**x,(-1)**y]});for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(chars[i].reduce((s,c,k)=>s+c*chars[j][k],0)!==(i===j?4:0))throw Error("char");
let purity=0;for(let a=0;a<=16;a++)for(let b=0;b<=16-a;b++)for(let c=0;c<=16-a-b;c++)for(let d=0;d<=16-a-b-c;d++){let p=[a,b,c,d],n=a+b+c+d;if(n===0)continue;let x=Array.from({length:4},(_,j)=>p.reduce((s,v,i)=>s+v*chars[i][j],0));if(x.slice(1).reduce((s,v)=>s+v*v,0)!==4*p.reduce((s,v)=>s+v*v,0)-n*n)throw Error("parseval");purity++}
return{frameNumerator:M,quarticControls:quartic,characterRows:chars,integerPurityControls:purity}}

console.log(JSON.stringify(controls(),null,2));
