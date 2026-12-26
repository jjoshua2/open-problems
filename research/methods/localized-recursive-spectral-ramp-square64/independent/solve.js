function altSolve(I,p,env,rank,expected){
 const Scale=10n**70n,Out=10n**55n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 const R=s=>{let[a,b]=String(s).split("/");if(b===undefined){if(a.includes(".")){let n=a.split(".")[1].length;return R(a.replace(".","")+"/"+10n**BigInt(n))}b="1"}let x=BigInt(a)*Scale,y=BigInt(b);return[fl(x,y),ce(x,y)]};
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],times=(a,k)=>k>=0?[a[0]*BigInt(k),a[1]*BigInt(k)]:[a[1]*BigInt(k),a[0]*BigInt(k)],mn=(a,b)=>[a[0]<b[0]?a[0]:b[0],a[1]<b[1]?a[1]:b[1]],mx=(a,b)=>[-mn([-a[1],-a[0]],[-b[1],-b[0]])[1],-mn([-a[1],-a[0]],[-b[1],-b[0]])[0]],divint=(a,k)=>[fl(a[0],BigInt(k)),ce(a[1],BigInt(k))],
 mul=(a,b)=>{let q=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return[fl(q[0],Scale),ce(q[3],Scale)]},
 div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive");let q=[fl(a[0]*Scale,b[0]),fl(a[0]*Scale,b[1]),fl(a[1]*Scale,b[0]),fl(a[1]*Scale,b[1])],z=[ce(a[0]*Scale,b[0]),ce(a[0]*Scale,b[1]),ce(a[1]*Scale,b[0]),ce(a[1]*Scale,b[1])];return[q.reduce((a,b)=>a<b?a:b),z.reduce((a,b)=>a>b?a:b)]};
 const one=R(1),zero=R(0),U=R("-4003314469/390625000"),sqrt=R("1414213562373096/1000000000000000"),ds=[[R("-183614/9375"),2],[R("-1217748933174571772731/37500000000000000000"),3],[sub(R(-28),times(sqrt,16)),4],[R(-128),6]],dim=R(rank.dim),ln=R("2103/50"),ks=[12,16,20,24,28,32,36,40,44,48,52,56,64,72,80,96,112,128];
 function poly(k){let term=one,sum=one;for(let j=1;j<=180;j++){term=divint(mul(term,k),j);sum=add(sum,term)}return sum}
 if(poly(ln)[0]<=dim[1])throw Error("ln dimension");
 const polys=new Map(ks.map(k=>[k,poly(R(k))]));
 function mean(e,don){return don.reduce((x,[L,s])=>mn(x,divint(sub(e,L),s)),R(56))}
 function ramp(e,don,en,recurse){let base=[one],B=[one],deltas=[];let m=mean(e,don);for(let a=0;a<56;a++)deltas[a]=don.map(([L,s])=>sub(add(L,R(s*(a+1))),e)).reduce(mx);
 for(let b=1;b<=56;b++){let v=mn(one,divint(m,b));base[b]=v;for(let a=0;a<b;a++){let d=deltas[a];if(d[1]<=0n)continue;if(d[0]<=0n)throw Error("ambiguous delta");let x=div(R(en[b][a]),times(d,2*(b-a)**2)),r=Math.max(0,a-2);v=mn(v,mul(x,recurse?B[r]:base[r]))}B[b]=v}return B}
 const times0=["0","1/40","1/20","1/10","1/5","3/10","1/2","3/4","1","2","4"],cuts=[16,24,32,40,48,56],same=(r,t)=>r.V===4&&r.T===t;let ncheck=0,counts=Array(5).fill(0),ambiguous=0,rows=[];
 for(let t of times0){let T=R(t),eq=(q)=>{let a=R(q.T);return a[0]<=T[1]&&a[1]>=T[0]&&q.V===4},mt=p.new.find(eq),th=I.thermal.find(a=>a.d===2&&eq(a)),pr=I.pressure.find(a=>a.d===2&&eq(a)),fr=I.composite.find(a=>a.d===2&&eq(a));let FU=fr?mn(U,times(R(fr.upper),64)):U,e=add(FU,mul(T,ln)),m=mean(e,ds);
 if(mt)for(let key of ["historical","joint_exact_dimension","matching"])m=mn(m,times(R(mt[key].Cmax),64));if(th)m=mn(m,times(R(th.C[1]),64));if(pr)for(let key of ["prior","old_composite","new"])if(pr[key]?.Cmax)m=mn(m,times(R(pr[key].Cmax),64));
 let mark=cuts.map(b=>mn(one,divint(m,b))),A=Array.from({length:5},()=>mark.slice());for(let k of t==="0"?[0]:ks){let E=add(FU,times(T,k));if(E[1]<ds.map(x=>x[0][0]).reduce((a,b)=>a>b?a:b))continue;
 let ab=[ramp(E,[ds[0]],env.simple,true),ramp(E,ds,env.simple,true),ramp(E,ds,env.strong,true),ramp(E,ds,env.strong,false)],TF=k?mn(one,div(dim,polys.get(k))):zero;
 for(let i=0;i<cuts.length;i++){let b=cuts[i],TR=k?mn(one,div(R(rank.rows[b].rank),polys.get(k))):zero;
 for(let j=0;j<5;j++)A[j][i]=mn(A[j][i],mn(one,add(ab[Math.min(j,3)===3&&j===4?2:j][b],j<3?TF:TR)))}
 }
 let exp=expected.rows.find(x=>x.T===t);for(let i=0;i<cuts.length;i++){let z=exp.rows[i],all=[mark[i],...A.map(x=>x[i])],names=["mark15","v2Simple15","multiSimple15","multiStrong15","singleRank15","recursiveRank15"];
 for(let j=0;j<all.length;j++){let [l,h]=all[j],a=ce(l,Out),b=ce(h,Out);if(a!==b||String(a)!==z[names[j]])throw Error("endpoint "+t+" "+cuts[i]+" "+names[j]+" "+a+" "+b+" "+z[names[j]]);ncheck++}
 let tests=[[5,0,"strict"],[5,4,"recursive"],[3,2,"envGain"],[5,3,"rankGain"],[2,1,"multi"]];for(let [j,k,name] of tests){let [a,b]=[all[j],all[k]],strict=a[1]<b[0];if(strict!==z[name]){if(!strict&&a[0]<=b[1]&&a[1]>=b[0]&&z[name])ambiguous++;else throw Error("flag "+name+" "+t+" "+cuts[i])}counts[tests.findIndex(x=>x[2]===name)]+=+strict}rows.push({T:t,b:cuts[i],upper:z.recursiveRank15})}
 }
 return{ncheck,counts,ambiguous,rows};}
