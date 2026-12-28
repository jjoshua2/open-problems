function energyAudit(mat,q,ng,rows,geom,constants){
const D=69720375229712477164533808935312303556800n,oldD=BigInt(mat.D),Q=q.map(BigInt),U=79492678531535n,Lo=79492678531523n;
const k=BigInt(constants.k),ku=BigInt(constants.ku),v=BigInt(constants.vl),vu=BigInt(constants.vu),s=BigInt(constants.self),su=BigInt(constants.su),fd=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),cd=(n,d)=>-fd(-n,d);
let n0=0n,k0=0n,x0=0n;for(let i=0;i<304;i++){let z=BigInt(mat.sz[i])*Q[i]*Q[i];n0+=z;k0+=z*BigInt(mat.K[i]);x0+=BigInt(mat.sz[i])*Q[i]*mat.A[i].reduce((a,x,j)=>a+BigInt(x)*Q[j],0n)}if(D%oldD)throw Error("oldD");x0*=D/oldD;
let C=geom.map(a=>{let row=Array(339).fill(0n);for(let[j,n,d]of a.n){if(D%BigInt(d))throw Error("scale");row[j]=BigInt(n)*(D/BigInt(d))}return row});
let newQ=[],hfQ=[];for(let i=0;i<339;i++){let R=rows[i],den=D*((k+ku)*BigInt(ng[i].K)+s+su-2n*U)+(v+vu)*BigInt(R.diag);if(den<=0n||String(den)!==R.den)throw Error("den");newQ.push(-(v+vu)*BigInt(R.r)/den);hfQ.push(-(v+vu)*BigInt(R.rh)/den);for(let j=0;j<339;j++)if(BigInt(ng[i].size)*C[i][j]!==BigInt(ng[j].size)*C[j][i])throw Error("sym")}
function evalRay(q){let N=n0,K=k0,X=x0;for(let i=0;i<339;i++){let z=q[i],sz=BigInt(ng[i].size);N+=sz*z*z;K+=sz*z*z*BigInt(ng[i].K);X+=2n*sz*z*BigInt(rows[i].r)+sz*z*z*C[i][i];for(let j=i+1;j<339;j++)X+=2n*sz*z*q[j]*C[i][j]}
let a=k*K*D+(X<0n?vu:v)*X+s*N*D,b=ku*K*D+(X<0n?v:vu)*X+su*N*D;let E=[fd(a,N*D),cd(b,N*D)];return {N,K,X,E,gain:U-E[1],trueGain:[Lo-E[1],U-E[0]]}}
let base=evalRay(newQ.map(()=>0n)),residual=evalRay(newQ),HF=evalRay(hfQ),adv=[HF.E[0]-residual.E[1],HF.E[1]-residual.E[0]],oldWidth=U-79089165438728n,newWidth=residual.E[1]-79089165438728n;
return JSON.parse(JSON.stringify({newQ,hfQ,base,residual,HF,adv,oldWidth,newWidth},(_,x)=>typeof x==="bigint"?String(x):x))
}