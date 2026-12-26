function distill(s,lambda=.85){
let {np,es,ph,n,base,feat,logfac,D}=s,P=Array.from({length:3},()=>Array(7).fill(0)),mx=-Infinity;for(let i=0;i<D;i++)mx=Math.max(mx,2*(base[i]+lambda*feat[i])-logfac[i%np]);
for(let e=0;e<es.length;e++)for(let m=0;m<np;m++){let i=e*np+m,w=Math.exp(2*(base[i]+lambda*feat[i])-logfac[m]-mx);for(let j=0;j<4;j++)P[n[e][j]][ph[m][j]]+=w}
P=P.map(a=>{let z=a.reduce((x,y)=>x+y,0);return a.map(v=>v/z)});let table=P.map(a=>a.map((v,j)=>.5*(Math.log(v)+s.lf[j])));return {P,table}
}
function coherentTable(s,alpha){return alpha.map(a=>{let p=Array.from({length:7},(_,j)=>a**(2*j)/s.F[j]),z=p.reduce((x,y)=>x+y,0);return p.map((v,j)=>.5*(Math.log(v/z)+s.lf[j]))})}
function evaluateTable(s,table,beta){
let {D,np,es,n,d,sl,ph,logfac,hops,diag,leak,pow,g,M}=s,amp=new Float64Array(D),mx=-Infinity;for(let e=0;e<es.length;e++)for(let m=0;m<np;m++){let i=e*np+m,v=sl[e]+beta*d[e]-logfac[m]/2;for(let j=0;j<4;j++)v+=table[n[e][j]][ph[m][j]];amp[i]=v;mx=Math.max(mx,v)}for(let i=0;i<D;i++)amp[i]=Math.exp(amp[i]-mx);
let N=0,E=0,E2=0,Lk=0;for(let e=0;e<es.length;e++)for(let m=0;m<np;m++){let i=e*np+m,a=amp[i],h=diag[i]*a;for(let j of hops[e])h-=amp[j*np+m];for(let x=0;x<4;x++){let k=ph[m][x],c=g*n[e][x];if(k<M)h-=c*Math.sqrt(k+1)*amp[i+pow[x]];if(k>0)h-=c*Math.sqrt(k)*amp[i-pow[x]]}N+=a*a;E+=a*h;E2+=h*h;Lk+=a*a*leak[i]}return {E:E/N/4,varProjected:E2/N-(E/N)**2,varFull:(E2+Lk)/N-(E/N)**2}}
function train(s){
let dist=distill(s),betas=[-.1,0,.1,.2,.3,.4,.5],qr=[],std=[];
for(let beta of betas)qr.push({beta,...evaluateTable(s,dist.table,beta)});
for(let c of [.7,.75,.8,.85,.9])for(let beta of betas){let alpha=[0,1,2].map(x=>c*(s.g*x/5+.05));std.push({c,alpha,beta,...evaluateTable(s,coherentTable(s,alpha),beta)})}
let qbest=qr.slice().sort((a,b)=>a.E-b.E)[0],sbest=std.slice().sort((a,b)=>a.E-b.E)[0],cur={alpha:sbest.alpha.slice(),beta:sbest.beta,E:sbest.E,varProjected:sbest.varProjected,varFull:sbest.varFull},history=[];
for(let steps of [[.025,.06,.06,.08],[.0125,.03,.03,.04],[.00625,.015,.015,.02]])for(let sweep=0;sweep<2;sweep++)for(let j=0;j<4;j++){let candidates=[cur];for(let sign of [-1,1]){let a=cur.alpha.slice(),b=cur.beta;if(j===3)b+=sign*steps[j];else a[j]+=sign*steps[j];if(a.some(x=>x<=.005))continue;let row={alpha:a,beta:b,...evaluateTable(s,coherentTable(s,a),b)};history.push({j,sign,steps,...row});candidates.push(row)}cur=candidates.sort((a,b)=>a.E-b.E)[0]}
return {dist,qr,std,qbest,sbest,independent:cur,history}
}