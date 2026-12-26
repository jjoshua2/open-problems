function alternate(old,nw,R){
 const less=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>a[0]*b[1]===b[0]*a[1],Q=x=>x.map(BigInt),M=(a,b)=>[a[0]*b[0],a[1]*b[1]],cap=(a,b)=>less(a,b)?a:b;
 function value(x){let [a,e]=x;return e>=0?[BigInt(a)*10n**BigInt(e),1n]:[BigInt(a),10n**BigInt(-e)]}
 function check(x,y){let v=value(y);if(less(v,x))throw Error("not upper"); if(BigInt(y[0])>0n&& !less(value([(BigInt(y[0])-1n).toString(),y[1]]),x))throw Error("not tight decimal")}
 const choose=(rows,T,d,modern)=>{let best=null,t=null;for(let x of rows){if(!x.C)continue;if(modern&&(!less(Q(x.A3),[1n,1n])||!less(Q(x.X),[1n,1n])))throw Error("ineligible");let a=Q(x.C);if(modern)a=[(a[0]+a[1]-1n)/a[1],1n];let q=Q(x.T),r=[q[0],q[1]*BigInt(T)];let y=a;for(let j=0;j<d;j++)y=M(y,r);if(best===null||less(y,best)){best=y;t=q}}return [best,t]};
 let sums={},checks=0,result=[];
 for(let r of R.rows){let half=r.id.endsWith("g0.7"),lc=half?[1n,1n]:[3n,4n],ls=half?[1n,1n]:[1n,2n],sc=half?[7n,5n]:[2n,1n],ss=M(sc,sc);
 let [x,t]=choose(old,r.T,r.d,false),[y,u]=choose(nw,r.T,r.d,true);if(!eq(t,Q(r.oldTeff))||!eq(u,Q(r.newTeff)))throw Error("selection");
 const a=cap(x,lc),b=cap(a,y),p=cap(x,ls),q=cap(p,y),wc=less(b,a),ws=less(q,p),dc=less(b,lc),ds=less(q,ls);if(wc!==r.strictC||ws!==r.strictS)throw Error("strict");for(let [k,v] of Object.entries({oldCharge:a,charge:b,oldSpin:p,spin:q,oldXn:M(sc,a),Xn:M(sc,b),oldXXoffsite:M(ss,a),XXoffsite:M(ss,b)})){check(v,r[k]);checks++}
 let S=sums[r.id]??={count:0,strictC:0,strictS:0,localStrictC:0,localStrictS:0};S.count++;S.strictC+=wc;S.strictS+=ws;S.localStrictC+=dc;S.localStrictS+=ds;result.push({id:r.id,T:r.T,d:r.d,strictC:wc,strictS:ws,localC:dc,localS:ds});
 }if(JSON.stringify(sums)!==JSON.stringify(R.wins))throw Error("count");return {sums,checks,result}}

if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(alternate(...process.argv.slice(2).map(f=>JSON.parse(fs.readFileSync(f,'utf8')))),null,2));}