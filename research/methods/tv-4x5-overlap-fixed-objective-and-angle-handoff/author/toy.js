function toy(){
let P=(a,b,off)=>{let x=(a>>off)&3,y=(b>>off)&3;return (x===1||x===2)&&(y===1||y===2)&&((a&~(3<<off))===(b&~(3<<off)))?1:0}; // 2P
let M=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>3*(a===b)-P(a,b,0)-P(a,b,1))); // 2(A0+A1−1/2)
let ranks=[],pivots=[];for(let n=0;n<=3;n++){let S=[...Array(8).keys()].filter(a=>[0,1,2].reduce((v,i)=>v+((a>>i)&1),0)===n),m=S.map(a=>S.map(b=>BigInt(M[a][b])));let det=1n;for(let k=0;k<m.length;k++){if(m[k][k]<0n)throw Error("PSD");if(!m[k][k]){for(let j=k+1;j<m.length;j++)if(m[k][j])throw Error("null");continue;}let z=m[k][k];pivots.push(String(z));for(let i=k+1;i<m.length;i++)for(let j=k+1;j<m.length;j++)m[i][j]=z*m[i][j]-m[i][k]*m[k][j];det*=z}ranks.push(S.length)}
let W0=[[1,2],[5,6]],W1=[[2,4],[3,5]],G0=W0.map(a=>W0.map(b=>a.filter(x=>b.includes(x)).length)),G1=W1.map(a=>W1.map(b=>a.filter(x=>b.includes(x)).length)),C=W0.map(a=>W1.map(b=>a.filter(x=>b.includes(x)).length));
// columns unnormalized, G0=G1=2I, C=I; c=.5 -> PSD [[I,I],[I,I]]
if(JSON.stringify(C)!=="[[1,0],[0,1]]")throw Error("cross");
return {ranks,pivots,G0,G1,C,c:"1/2",exactFloor:"1/2"}
}