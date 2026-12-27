function verify(orig,submitted,sc19){const S=10n**18n,D=10n**12n,ceil=(n,d)=>(n+d-1n)/d;
const run=(r)=>{const delta=BigInt(r.HF[0])-BigInt(r.U),B=BigInt(r.B),x=delta*delta,y=B*10n**6n;if(delta!==BigInt(r.delta)||x<=0n||x>y)throw Error('premise');
const p=ceil(S*y,x+y),mean=2n*S-ceil(2n*S*y,x+y),alpha=x*S/y;
if(p!==BigInt(r.pHi)||S-p!==BigInt(r.depletionLo))throw Error('original');
const active=BigInt(r.HF[0])-BigInt(r.activeU??r.U),xa=active*active;if(xa<=0n||xa>y)throw Error('active premise');
const act=2n*S-ceil(2n*S*y,xa+y);
if(!(mean===2n*(S-p)||mean===2n*(S-p)+1n))throw Error('rounding');
return {N:r.N??19,r:r.r10??10*r.r,alphaNum:String(x),alphaDen:String(y),alphaLo:String(alpha),pHi:String(p),probLo:String(S-p),meanLo:String(mean),activeMeanLo:String(act)}};
let a=orig.map(run);a.forEach((r,i)=>{let q=submitted[i];if(r.N!==q.N||r.r!==q.r10||r.alphaLo!==q.alphaLo||r.probLo!==q.probNonHFLo||r.meanLo!==q.newMeanLo||r.activeMeanLo!==q.activeMeanLo||BigInt(q.gain)!==BigInt(r.meanLo)-BigInt(q.oldMeanLo)||BigInt(q.alpha[0])*BigInt(r.alphaDen)!==BigInt(q.alpha[1])*BigInt(r.alphaNum))throw Error('addendum mismatch');});return {balanced:a,optionalSC19:sc19.map(run),occupationCheck:Array.from({length:115},(_,m)=>m-(m===0?0:1)-(m===2?1:0))}}