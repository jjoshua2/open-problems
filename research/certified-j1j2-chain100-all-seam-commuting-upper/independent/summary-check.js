function summary(rows,summary,prior){
let cmp=(a,b)=>BigInt(a[0])*BigInt(b[1])-BigInt(a[1])*BigInt(b[0]),assert=(x,m)=>{if(!x)throw Error(m)},out=[];
for(let r of rows){let s=summary.find(x=>x.j===r.j),p=prior.matrices.find(x=>x.j===r.j),rr=r.rows.filter(x=>!x.alt),best=rr.reduce((a,b)=>cmp(a.site,b.site)<=0n?a:b),fixed=rr.find(x=>x.d===60),A=r.rows.filter(x=>x.alt);
for(let a of A){let d=BigInt(a.d),f=M=>d*d*BigInt(M[0][0])-d*(BigInt(M[0][1])+BigInt(M[1][0]))+BigInt(M[1][1]);assert(cmp(a.site,[f(p.H),800n*f(p.G)])===0n,'prior alternate')}
assert(s.refitD===best.d&&s.newUpper===best.siteUpper&&s.newRaw===best.rawUpper&&s.fixedUpper===fixed.siteUpper,'summary');assert(best.strict&&fixed.strict&&rr.filter(x=>x.strict).length===s.strictGrid&&A.filter(x=>x.strict).length===s.strictAlternating,'strict census');
let gain=(r,g,down)=>{let [a,b]=s.prior.map(BigInt),[c,d]=r.site.map(BigInt),n=a*d-b*c,den=b*d;assert(cmp([n,den],g)===0n&&String(n*10n**12n/den)+'/1000000000000'===down,'gain')};gain(best,s.gain,s.gainDown);gain(fixed,s.fixedGain,s.fixedGainDown);out.push({j:r.j,best:best.siteUpper,raw:best.rawUpper,d:best.d,fixed:fixed.siteUpper,strict:rr.filter(x=>x.strict).length,alternateStrict:0})
}return out
}