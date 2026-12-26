function toy(){
let q=[0,1,-1,0],psi=Array.from({length:64},(_,m)=>q[m&3]*q[(m>>2)&3]*q[(m>>4)&3]),apply=(v,i,j)=>{let out=Array(64).fill(0);for(let m=0;m<64;m++){let k=((m>>i)^(m>>j))&1;out[m]+=(k?-1:1)*v[m];if(k)out[m^(1<<i)^(1<<j)]+=2*v[m]}return out},dot=(v,w)=>v.reduce((n,x,i)=>n+x*w[i],0),a=apply(psi,1,2),b=apply(psi,3,4),ops=[[0,1],[2,3],[4,5],[1,2],[3,4],[0,5]],cross=ops.map(([i,j])=>dot(a,apply(b,i,j)));
return {norm:dot(psi,psi),leftRightGram:dot(a,b),cross,closureNonzero:cross[5]!==0,absentSeamSelf:dot(a,apply(a,3,4))}
}