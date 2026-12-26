function tailProof(rows){
 const S=10n**100n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),Q=(a,b=1n)=>{if(typeof a==="string"&&a.includes("/"))[a,b]=a.split("/");return [fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))]},add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],t=(a,k)=>[a[0]*BigInt(k),a[1]*BigInt(k)],mulU=(a,b)=>ce(a*b,S),mulL=(a,b)=>fl(a*b,S),divU=(a,b)=>{if(b<=0n)throw Error("div");return ce(a*S,b)},sqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let z=(x+n/x)/2n;if(z>=x)return x;x=z}},sqrtU=a=>sqrt(a*S)+1n;
 const comb=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z},fall=(n,m)=>{let z=1n;for(let i=0;i<m;i++)z*=BigInt(n-i);return z};
 const clamp=x=>x>S?S:x<0n?0n:x,alpha=Q(4,5)[1],Cstar=Q("2828427124747/1000000000000")[1],one=S,omega=5;
 if(mulL(Cstar,Cstar)<=8n*S)throw Error("star norm");
 let powers=[one];for(let j=1;j<=16;j++)powers.push(mulU(powers[j-1],alpha));
 function momentRec(p,delta){let A=[one,sqrtU(p)];for(let m=2;m<=16;m++){let sum=0n;for(let k=0;k<m;k++)sum+=comb(m,k+1)*mulU(powers[k],A[m-1-k]);let den=BigInt(omega*m)*S-delta;if(den<=0n)throw Error("resolvent");A[m]=divU(mulU(mulU(alpha,Cstar),sum),den)}let F=A.map(x=>mulU(x,x));F[0]=one;F[1]=p;return F}
 function cap(F,k){let b=one,m=0;for(let j=1;j<=Math.min(k,F.length-1);j++){let z=ce(F[j],fall(k,j));if(z<b){b=z;m=j}}return{value:clamp(b),m}}
 const cut=[1,2,3,4,5,6,8,10,12,16],Tcut=["1/1000","1/400","1/200","1/100","3/200","1/50","1/40","1/25"];
 function expNegU(x){if(x<=0n)return one;let term=one,sum=one;for(let j=1;j<=220;j++){term=fl(term*x,S*BigInt(j));sum+=term}return divU(one,sum)}
 function powU(x,L){let y=one;for(let j=0;j<L;j++)y=mulU(y,x);return y}
 const bTherm=divU(one,one-expNegU(Q(5,2)[0]));
 function thermTail(L,U,Le,h,T){let dim=comb(L,L/2)**2n,pref=powU(bTherm,L)*dim,
 // βh - β′(Ecut−Le), β′=1/2; choose lower x for upper exp(-x)
 x=fl(h[0]*S,T[1])-ce(add(sub(U,Le),h)[1],2n);if(x<=0n)return one;return clamp(mulU(pref,expNegU(x)))}
 function centeredTotal(L,k,bare=false){let lam=Q((bare?32:16)*L,25)[1],v=one,m0=0,b=one;for(let m=1;m<=Math.min(k,512);m++){v=divU(mulU(v,lam),BigInt(k-m+1)*S);if(v<b){b=v;m0=m}}return{upper:String(clamp(b)),m:m0,mark:String(clamp(ce(lam,BigInt(k))))}}
 let all=[];
 for(let x of rows){let L=x.N,U=t(Q(x.upper),L),Le=t(Q(x.Le),L),Ltrue=t(Q(x.lower),L),deltaGap=sub(U,Ltrue),p=ce(sub(U,Le)[1],BigInt(omega*L)),pOld=Q(x.oldP)[1],mom=momentRec(p,0n),ground=[];
 for(let k of cut){let a=cap(mom,k),old=clamp(ce(pOld,BigInt(k))),mark=clamp(ce(p,BigInt(k)));ground.push({k,m:a.m,upper:String(a.value),matchedMark:String(mark),oldMark:String(old),union:String(clamp(a.value*BigInt(L))),oldUnion:String(clamp(old*BigInt(L))),strict:a.value<mark,unionStrict:clamp(a.value*BigInt(L))<clamp(mark*BigInt(L))})}
 let total=[L,3*L/2,2*L,3*L].map(k=>({k,...centeredTotal(L,k)})),bareTotal=[2*L,3*L,4*L].map(k=>({k,...centeredTotal(L,k,true)})),thermal=[];
 for(let ts of Tcut){let T=Q(ts),best=cut.map(k=>({k,u:one,mark:one,h:null,hm:null,tail:null,m:0,union:one,unionMark:one,hu:null,hum:null})),feasible=0;
 for(let h10=1;h10<=50;h10++){let h=Q(h10,10),Delt=add(deltaGap,h)[1];if(Delt>=5n*S)continue;feasible++;
 let pH=ce(add(sub(U,Le),h)[1],BigInt(omega*L)),F=momentRec(pH,Delt),tail=thermTail(L,U,Le,h,T);
 for(let j=0;j<cut.length;j++){let k=cut[j],cap0=cap(F,k),c=clamp(cap0.value+tail),mk=clamp(ce(pH,BigInt(k))+tail);if(mk<best[j].mark){best[j].mark=mk;best[j].hm=h10}if(c<best[j].u){best[j].u=c;best[j].h=h10;best[j].tail=tail;best[j].m=cap0.m}let u=clamp(BigInt(L)*cap0.value+tail),um=clamp(BigInt(L)*ce(pH,BigInt(k))+tail);if(u<best[j].union){best[j].union=u;best[j].hu=h10}if(um<best[j].unionMark){best[j].unionMark=um;best[j].hum=h10}}
 }
 thermal.push({T:ts,feasible,best:best.map(a=>({k:a.k,upper:String(a.u),matchedMark:String(a.mark),strict:a.u<a.mark,h10:a.h,markH10:a.hm,tail:a.tail===null?null:String(a.tail),m:a.m,union:String(a.union),unionMatchedMark:String(a.unionMark),unionStrict:a.union<a.unionMark,unionH10:a.hu,unionMarkH10:a.hum}))});
 }
 all.push({id:x.id,N:L,p:String(p),pOld:String(pOld),gap:deltaGap.map(String),ground,total,bareTotal,thermal,mom:mom.map(String)});
 }
 return{scale:String(S),rows:all,bTherm:String(bTherm),Cstar:String(Cstar)};
}
function commControls(){
 let N=64,M=Array.from({length:N},()=>Array(N).fill(0)),pop=x=>{let p=0;while(x){p++;x&=x-1}return p},n=Array.from({length:N},(_,m)=>(m&1)+(m>>3&1));
 for(let m=0;m<N;m++)for(let sp=0;sp<2;sp++)for(let j=1;j<=2;j++)for(let [a,b] of [[sp*3,sp*3+j],[sp*3+j,sp*3]])if((m>>b&1)&&!(m>>a&1)){let z=m^(1<<b),sign=(pop(m&((1<<b)-1))+pop(z&((1<<a)-1)))%2?1:-1;M[z^(1<<a)][m]+=sign}
 const trans=A=>A.map((r,i)=>r.map((v,j)=>A[j][i])),mul=(A,B)=>A.map((r,i)=>r.map((v,j)=>r.reduce((s,a,k)=>s+a*B[k][j],0))),scale=(A,q)=>A.map(r=>r.map(x=>q*x)),sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v-B[i][j])),eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j])),comm=A=>A.map((r,i)=>r.map((x,j)=>x*(n[i]-n[j]))),I=M.map((r,i)=>r.map((v,j)=>Number(i===j)));
 let C=scale(comm(M),-1),D=comm(C),T=C;for(let k=0;k<=16;k++){if(!eq(T,k%2?D:C))throw Error("nested comm");T=comm(T)}
 for(let A of [C,D]){let G=mul(trans(A),A),P=mul(mul(G,sub(G,scale(I,2))),sub(G,scale(I,8)));if(P.some(r=>r.some(x=>x!==0)))throw Error("star spectrum")}
 // direct finite scalar polynomial coefficient: B^j C = C (B+δ)^j for each delta=±α; sum over j gives binomial.
 const ch=(n,k)=>{let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r};let checks=0;
 for(let m=1;m<=16;m++)for(let k=0;k<m;k++){let z=0;for(let j=k;j<m;j++)z+=ch(j,k);if(z!==ch(m,k+1))throw Error("normal order");checks++}
 return{Fock:64,nested:17,gramPolynomial:2,normalOrder:checks};
}
function directTotalCheck(result){
 const S=BigInt(result.scale);let n=0;for(let row of result.rows)for(let [list,a] of [[row.total,16],[row.bareTotal,32]])for(let z of list){let m=z.m,k=z.k,num=BigInt(a*row.N)**BigInt(m),den=25n**BigInt(m);for(let j=0;j<m;j++)den*=BigInt(k-j);if(BigInt(z.upper)*den<num*S)throw Error("factorial direct product");n++}return n;
}
function replayTail(inputs,expected,source){
 if(inputs.length!==3||source.official.length!==6)throw Error("scope");
 const ids=["HubbardHolstein/chain_32_A_e32_U1_w5_g4","HubbardHolstein/chain_32_O_e32_U1_w5_g4","HubbardHolstein/chain_504_A_e504_U1_w5_g4"];
 for(let i=0;i<3;i++){let x=inputs[i],o=source.official.filter(a=>"HubbardHolstein/"+a.id===ids[i]);if(x.id!==ids[i]||x.N!==(i===2?504:32)||o.length!==2||o[0].raw!==o[1].raw||o[0].sha!==o[1].sha)throw Error("geometry");let j=JSON.parse(o[0].raw);if(j.instance_id!==x.id||j.model!=="HubbardHolstein"||j.n_sites!==x.N||j.params.U!==1||j.params.g!==4||j.params.w!==5||j.params.t!==1||j.params.N_up!==x.N/2||j.params.N_dn!==x.N/2||j.boundary!==(i===1?"O":"A"))throw Error("source parameters");
 if(x.Le!==source.priorGround[i].lower||x.oldP!==source.priorGround[i].P_residual_upper||x.upper!==(i===2?"-304681709063/50000000000":"-1522825787547/250000000000")||x.lower!==["-621/100","-397/64","-621/100"][i])throw Error("anchor");}
 let r=tailProof(inputs),c=commControls(),n=directTotalCheck(r);if(JSON.stringify(r)!==JSON.stringify(expected))throw Error("exact replay");return{controls:c,directTotal:n,rows:3,counts:{ground:r.rows.reduce((a,b)=>a+b.ground.filter(x=>x.strict).length,0),groundUnion:r.rows.reduce((a,b)=>a+b.ground.filter(x=>x.unionStrict).length,0),thermal:r.rows.reduce((a,b)=>a+b.thermal.reduce((p,t)=>p+t.best.filter(x=>x.strict).length,0),0),thermalUnion:r.rows.reduce((a,b)=>a+b.thermal.reduce((p,t)=>p+t.best.filter(x=>x.unionStrict).length,0),0)}}}