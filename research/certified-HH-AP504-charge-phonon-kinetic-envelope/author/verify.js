
function verifyWindows(rows){
 const S=1000000000000n,fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),out=[];
 for(let r of rows){let count=0,min=null;for(let a of r.cases){let b=electron(6,a.u,a.d);if(b.N!==a.N||a.q.length!==a.N||a.q.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error("q");let lo=null;for(let i=0;i<b.N;i++){let z=BigInt(r.V*(2*b.D[i]-(a.u+a.d)+3))*5n*BigInt(a.q[i]);for(let j of b.adj[i])z-=12n*BigInt(a.q[j]);let t=fd(z*S,10n*BigInt(a.q[i]));if(lo===null||t<lo)lo=t}if(String(lo)!==a.lower)throw Error("row lower");if(min===null||lo<min)min=lo;count+=a.N*(a.u===a.d?1:2)}
 if(count!==4096||String(min)!==r.min||String(84n*min+BigInt(r.V)*126n*S)!==r.lambda)throw Error("coverage");out.push({V:r.V,min:r.min,lambda:r.lambda,count})
 }return out
}
function chargeBounds(row,lambdaRows,freeTick){
 const T=1000000000000n,G=T,fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b),g=BigInt(row.g),U=BigInt(row.U),Cupper=cd(2n*g*g*504n*T,G*G),ueNum=25n*G*G-4000n*g*g,ueDen=1000n*G*G;
 let lines=[{V:0,lambda:BigInt(freeTick)}];for(let r of lambdaRows){lines.push({V:r.V,lambda:BigInt(r.lambda)});lines.push({V:-r.V,lambda:BigInt(r.lambda)-BigInt(r.V)*252n*T})}let lower=0n,upper=252n*T,lAt=null,uAt=null,all=[];for(let p of lines){let I=p.lambda-Cupper,slope=ueNum-BigInt(p.V)*ueDen;if(slope<0n){let d=fd((I-U)*ueDen,-slope);if(d>lower){lower=d;lAt=p.V}all.push({V:p.V,lower:String(d)})}else if(slope>0n){let d=cd((U-I)*ueDen,slope);if(d<upper){upper=d;uAt=p.V}all.push({V:p.V,upper:String(d)})}}
 return{g:row.g,lower:String(lower),upper:String(upper),lAt,uAt,all,A:String(BigInt(freeTick)-Cupper),constUpper:String(Cupper)}
}
