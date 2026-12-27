const D=10n**12n,G=1284523257870n,GG=Number(G)/1e12;
function ceilp(a,b){if(a<0n||b<=0n)throw Error("ceil");return (a+b-1n)/b}
function cfPen(M,ell,g=G){let n65=65n,tail=9n*D,x=(n65-4n)*D-2n*tail;
 if(x<0n||x*x<16n*g*g*n65||n65*D*D<4n*g*g||(BigInt(M+1)*D/2n-2n*D-ell)*D<=2n*g*g)throw Error("tail");
 let pen=[],pmin=null;for(let r=0;r<=M;r++){let p=9n*D+BigInt(r)*D/2n-ell;for(let n=64;n>=M+1-r;n--){p=BigInt(n+r)*D/2n-2n*D-ell-ceilp(g*g*BigInt(n+1),p);if(p<=0n)throw Error("pivot");if(pmin===null||p<pmin)pmin=p;}pen.push(p)}
 return{pen,pmin};
}
function q5Graph(M,ell,g=G){const b=M+2,last=b**4,rows=[],idx=new Map(),pen=cfPen(M,ell,g).pen;
 for(let a=0;a<=M;a++)for(let c=0;c<=M-a;c++)for(let d=0;d<=M-a-c;d++)for(let e=0;e<=M-a-c-d;e++)for(let f=0;f<=M-a-c-d-e;f++){let n=a+c+d+e+f;if(n){let x=a+b*c+b*b*d+b**3*e+last*f;idx.set(x,rows.length);rows.push({x,n,n0:a,fac:[a,c,d,e,f]});}}
 let N=rows.length,ind=new Int32Array(N*4).fill(-1),w=new Float64Array(N*4),dia=new Float64Array(N),wt=new Uint8Array(N).fill(1);
 for(let [i,{x,n,n0}]of rows.entries()){let j=i*4,lr=Math.floor(x/b)+n0*last,rr=x*b%(b*last)+Math.floor(x/last);
 dia[i]=n*.5-(n===M?Number(g*g*BigInt(n0+1))/Number(pen[n-n0])/1e12:0);
 ind[j]=idx.get(lr);ind[j+1]=idx.get(rr);w[j]=w[j+1]=-1;
 if(n<M){ind[j+2]=idx.get(x+1);w[j+2]=-Number(g)/1e12*Math.sqrt(n0+1)}
 if(n0&&n>1){ind[j+3]=idx.get(x-1);w[j+3]=-Number(g)/1e12*Math.sqrt(n0)}
 }
 return {M,ell,g,pen,rows,idx,b,last,N,ind,w,dia,wt};
}
function dot(a,b,wt){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i]*wt[i];return s}
function mv(g,x,y){for(let i=0;i<g.N;i++){let z=g.dia[i]*x[i],k=i*4;for(let l=0;l<4;l++){let j=g.ind[k+l];if(j>=0)z+=g.w[k+l]*x[j]}y[i]=z}}
function normalize(x,w){let z=Math.sqrt(dot(x,x,w));for(let i=0;i<x.length;i++)x[i]/=z;return z}
function sturm(a,b,x){let p=a[0]-x,k=p<0?1:0;if(Math.abs(p)<1e-20)p=-1e-20;for(let i=1;i<a.length;i++){p=a[i]-x-b[i-1]*b[i-1]/p;if(p<0)k++;if(Math.abs(p)<1e-20)p=-1e-20;}return k}
function tridiagGround(a,b){let lo=Math.min(...a)-2*Math.max(...b)-1,hi=Math.min(...a);for(let i=0;i<80;i++){let m=(lo+hi)/2;if(sturm(a,b,m)>0)hi=m;else lo=m;}let E=(lo+hi)/2,shift=lo-1e-8,n=a.length,p=a.slice(),x=Array(n).fill(1/Math.sqrt(n));for(let it=0;it<5;it++){p[0]=a[0]-shift;for(let i=1;i<n;i++){let m=b[i-1]/p[i-1];p[i]=a[i]-shift-m*b[i-1];x[i]-=m*x[i-1];}x[n-1]/=p[n-1];for(let i=n-2;i>=0;i--)x[i]=(x[i]-b[i]*x[i+1])/p[i];let z=Math.sqrt(x.reduce((s,t)=>s+t*t,0));for(let i=0;i<n;i++)x[i]/=z;}return {E,c:x};}
function lanczos(g,init,m=100){
 let prev=new Float64Array(g.N),cur=Float64Array.from(init),a=[],b=[],tmp=new Float64Array(g.N),v0=Float64Array.from(cur);normalize(cur,g.wt);v0.set(cur);
 for(let k=0;k<m;k++){mv(g,cur,tmp);let bp=k?b[k-1]:0;for(let i=0;i<g.N;i++)tmp[i]-=bp*prev[i];let al=dot(cur,tmp,g.wt);a.push(al);for(let i=0;i<g.N;i++)tmp[i]-=al*cur[i];let bl=normalize(tmp,g.wt);b.push(bl);[prev,cur,tmp]=[cur,tmp,prev];if(bl<1e-14)break;}
 const {E,c}=tridiagGround(a,b.slice(0,-1));
 prev.fill(0);cur.set(v0);let out=new Float64Array(g.N);for(let k=0;k<a.length;k++){for(let i=0;i<g.N;i++)out[i]+=c[k]*cur[i];if(k+1<a.length){mv(g,cur,tmp);let bp=k?b[k-1]:0;for(let i=0;i<g.N;i++)tmp[i]=(tmp[i]-bp*prev[i]-a[k]*cur[i])/b[k];[prev,cur,tmp]=[cur,tmp,prev];}}
 normalize(out,g.wt);mv(g,out,tmp);let en=dot(out,tmp,g.wt),var0=0;for(let i=0;i<g.N;i++){let x=tmp[i]-en*out[i];var0+=g.wt[i]*x*x}if(dot(out,v0,g.wt)<0)for(let i=0;i<g.N;i++)out[i]=-out[i];return{out,E:en,var0,Ritz:E,steps:a.length};
}
function q5Proof(g,q){
 const {M,ell,rows,b,last,idx,pen}=g,gg=g.g;let V=q.map(BigInt);if(V.length!==rows.length||V.some(x=>x<=0n))throw Error("positive");let get=x=>{let i=idx.get(x);return i===undefined?0n:V[i]},bad=0,min=null,boundary=0;
 for(let [i,{x,n,n0}]of rows.entries()){let l=Math.floor(x/b)+n0*last,r=x*b%(b*last)+Math.floor(x/last),v=V[i],h=D*BigInt(n)*v-2n*D*(get(l)+get(r))-2n*gg*(n<M?get(x+1):0n)-2n*gg*BigInt(n0)*(n0&&n>1?get(x-1):0n),z=h-2n*ell*v;
 if(n===M){z=z*pen[n-n0]-2n*gg*gg*BigInt(n0+1)*v;boundary++;}else z*=D;
 if(z<0n)bad++;if(min===null||z<min)min=z;}
 return {M,ell:String(ell),dim:V.length,boundary,bad,min:String(min),pmin:String(cfPen(M,ell,gg).pmin)};
}
function q5Candidate(M,ell,steps=120){let g=q5Graph(M,ell),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);let init=g.rows.map(({fac})=>fac.reduce((s,n,j)=>s*(j===0?2.4:.5)**n/Math.sqrt(F[n]),1)),v=lanczos(g,init,steps),ma=v.out.reduce((s,x)=>Math.max(s,x),0),q=g.rows.map(({fac},i)=>String(BigInt(Math.round(v.out[i]/ma*fac.reduce((s,n)=>s*Math.sqrt(F[n]),1)*1e24))));let r;try{r=q5Proof(g,q)}catch(e){r={error:e.message,minQ:q.reduce((s,x)=>BigInt(x)<s?BigInt(x):s,BigInt(q[0])).toString()}}return {q,r,e:v.E,var:v.var0,Ritz:v.Ritz,steps:v.steps}};

function q5Polish(M,ell,steps=800){
 let g=q5Graph(M,ell),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);
 let init=g.rows.map(({fac})=>fac.reduce((s,n,j)=>s*(j===0?2.5:.5)**n/Math.sqrt(F[n]),1)),v=lanczos(g,init,140),x=Float64Array.from(v.out,a=>Math.abs(a)+1e-20),y=new Float64Array(g.N);
 let sh=30;for(let k=0;k<steps;k++){mv(g,x,y);let ma=0;for(let i=0;i<g.N;i++){y[i]=sh*x[i]-y[i];if(!(y[i]>0))throw Error("power");ma=Math.max(ma,y[i]);}for(let i=0;i<g.N;i++)y[i]/=ma;[x,y]=[y,x];}
 let q=g.rows.map(({fac},i)=>String(BigInt(Math.round(x[i]*fac.reduce((s,n)=>s*Math.sqrt(F[n]),1)*1e32))));let r=q5Proof(g,q);return {q,r};
}

function relativeGraph(gen,selected=[]){
 const Nsites=30n,bits=5n,last=bits*(Nsites-1n),mask=(1n<<(bits*Nsites))-1n,L=x=>(x>>bits)|((x&31n)<<last),R=x=>((x<<bits)&mask)|(x>>last);
 let X=[0n],Y=[0n],idx=new Map([[0n,0]]),level=[1],front=0,end=1;
 function canon(x,y){return x<=y?[x,y]:[y,x]}
 function nb(x,y){return [canon(L(x),R(y)),canon(R(x),L(y)),canon(x+1n,y+1n),...(x&31n?[canon(x-1n,y-1n)]:[])]}
 for(let k=1;k<=gen;k++){for(let i=front;i<end;i++)for(let [x,y]of nb(X[i],Y[i]))if(!idx.has(x)){idx.set(x,X.length);X.push(x);Y.push(y)}front=end;end=X.length;level.push(end);}
 for(let [a,b]of selected){let x=BigInt(a),y=BigInt(b);if(!idx.has(x)){idx.set(x,X.length);X.push(x);Y.push(y)}}
 let rankMax=gen+selected.length;let N=X.length,ind=new Int32Array(N*4).fill(-1),w=new Float64Array(N*4),dia=new Float64Array(N),wt=new Uint8Array(N),off=new Float64Array(N),n0a=new Uint8Array(N),F=[1],rawFac=new Float64Array(N),init=new Float64Array(N);
 for(let i=1;i<=40;i++)F.push(F[i-1]*i);let maxRank=0;
 for(let i=0;i<N;i++){let x=X[i],y=Y[i],n=0,f=1,start=1,z=x,j=0;while(z){let m=Number(z&31n),dist=Math.min(j,30-j);n+=m;f*=F[m];start*=(j===0?2.2:.8**dist)**m;z>>=bits;j++}dia[i]=n*.5;maxRank=Math.max(maxRank,n);rawFac[i]=f;n0a[i]=Number(x&31n);wt[i]=x===y?1:2;init[i]=start/Math.sqrt(f);
 let y0=nb(x,y),n0=n0a[i],ww=[-1,-1,-GG*Math.sqrt(n0+1),-GG*Math.sqrt(n0)];for(let j=0;j<y0.length;j++){let k=idx.get(y0[j][0]);if(k!==undefined){ind[i*4+j]=k;w[i*4+j]=ww[j]}}}
 return {N,gen,maxRank,X,Y,idx,L,R,nb,level,ind,w,dia,wt,n0a,rawFac,init};
}
function relativeCandidate(gen,steps=100){
 let g=relativeGraph(gen),v=lanczos(g,g.init,steps),max=v.out.reduce((s,a)=>Math.max(s,Math.abs(a)),0),q=Array.from(v.out,(x,i)=>String(BigInt(Math.round(x/max*Math.sqrt(g.rawFac[i])*1e22))));
 return {q,e:v.E,var:v.var0,ritz:v.Ritz,N:g.N,levels:g.level,steps:v.steps};
}
function relativeExact(g,q,pole){
 let V=q.map(BigInt),{N,X,Y,idx,L,R,nb,gen,wt,maxRank}=g;if(V.length!==N)throw Error("q");let get=x=>V[idx.get(x)]??0n,qmap=(x,y)=>x<=y?get(x):get(y),outside=new Map(),F=[1n];for(let i=1;i<=maxRank+1;i++)F.push(F[i-1]*BigInt(i));
 let Z=0n,H=0n,RR=0n,leak=0n,expanded=0n,expandedLeak=0n,zero=0;
 function row(x,y,v,inward){let n=0n,f=1n,key=x,n0=x&31n,W=x===y?1n:2n;while(key){let m=key&31n;n+=m;f*=F[Number(m)];key>>=5n}if(n>BigInt(maxRank+1)||F[maxRank+1]%f)throw Error("factorial");let Wf=W*F[maxRank+1]/f;
 let h=D*n*v-2n*D*(qmap(L(x),R(y))+qmap(R(x),L(y)))-2n*G*(qmap(x+1n,y+1n)+(n0?n0*qmap(x-1n,y-1n):0n));
 RR+=Wf*h*h;if(inward){Z+=Wf*v*v;H+=Wf*v*h;expanded+=W;if(!v)zero++}else {leak+=Wf*h*h;expandedLeak+=W}}
 for(let i=0;i<N;i++){for(let [x,y]of nb(X[i],Y[i]))if(!idx.has(x))outside.set(x,y);row(X[i],Y[i],V[i],true)}
 for(let [x,y]of outside)row(x,y,0n,false);
 const S=2n*D,VN=RR*Z-H*H,VD=S*S*Z*Z;if(VN<0n)throw Error("variance");
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 let U=ceil(H*D,S*Z),Tn=null,Td=null,LL=null;
 if(pole!==null&&pole!==undefined){let pn=pole*S*Z-D*H;if(pn<=0n)throw Error("mean not below pole");Tn=pole*S*H-D*RR;Td=S*pn;LL=floor(Tn*D,Td);}
 return {gen,maxRank,rows:N,expanded:String(expanded),exterior:outside.size,expandedLeak:String(expandedLeak),zero,Z:String(Z),H:String(H),R:String(RR),leak:String(leak),variance24:String(ceil(VN*10n**24n,VD)),L:LL===null?null:String(LL),U:String(U),width12:LL===null?null:String(U-LL),pole:pole===null?null:String(pole),Tn:Tn===null?null:String(Tn),Td:Td===null?null:String(Td)};
}

function omittedScores(g,q){
 let {N,X,Y,idx,L,R,nb}=g,Q=q.map(Number),max=Q.reduce((s,a)=>Math.max(s,Math.abs(a)),0),outside=new Map(),get=(x,y)=>{let i=idx.get(x<=y?x:y);return i===undefined?0:Q[i]/max},F=[1];for(let i=1;i<=40;i++)F.push(F[i-1]*i);for(let j=0;j<N;j++)for(let [x,y]of nb(X[j],Y[j]))if(!idx.has(x))outside.set(x,y);
 let r=[],total=0;for(let [x,y]of outside){let z=x,f=1,n=0,n0=Number(x&31n);while(z){let a=Number(z&31n);f*=F[a];n+=a;z>>=5n}
 let h=-(get(L(x),R(y))+get(R(x),L(y)))-GG*(get(x+1n,y+1n)+(n0?n0*get(x-1n,y-1n):0));let w=(x===y?1:2)*h*h/f;total+=w;r.push({x,y,w,n});}
 r.sort((a,b)=>b.w-a.w||(a.x<b.x?-1:1));
 return {r,total};
}
function adaptiveStep(gen,selected,q,cap,steps){
 let g=relativeGraph(gen,selected),{r,total}=omittedScores(g,q),take=Math.min(cap,r.length),extra=r.slice(0,take),covered=extra.reduce((s,z)=>s+z.w,0)/total;let maxrank=extra.reduce((m,x)=>Math.max(m,x.n),0),sel=selected.concat(extra.map(z=>[String(z.x),String(z.y)]));
 let b=relativeGraph(gen,sel),init=new Float64Array(b.N);for(let i=0;i<g.N;i++)init[i]=Number(q[i])/Math.sqrt(g.rawFac[i])/1e22;
 let v=lanczos(b,init,steps),max=v.out.reduce((s,a)=>Math.max(s,Math.abs(a)),0),q2=Array.from(v.out,(x,i)=>String(BigInt(Math.round(x/max*Math.sqrt(b.rawFac[i])*1e22))));
 let proof=relativeExact(b,q2,-3637000000000n);return {q:q2,selected:sel,e:v.E,ritz:v.Ritz,var:v.var0,proof,covered,maxrank,steps:v.steps};
}

function sha256Ascii(s){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
 const z=new Uint8Array(Math.ceil((s.length+9)/64)*64);for(let i=0;i<s.length;i++){let c=s.charCodeAt(i);if(c>127)throw Error('ascii');z[i]=c;}z[s.length]=128;
 let bits=BigInt(s.length)*8n;for(let k=0;k<8;k++)z[z.length-k-1]=Number(bits>>BigInt(8*k)&255n);
 let W=new Uint32Array(64),rr=(x,n)=>(x>>>n)|(x<<(32-n));
 for(let p=0;p<z.length;p+=64){
 for(let i=0;i<16;i++)W[i]=(z[p+4*i]<<24)|(z[p+4*i+1]<<16)|(z[p+4*i+2]<<8)|z[p+4*i+3];
 for(let i=16;i<64;i++){let u=W[i-15],v=W[i-2],s0=rr(u,7)^rr(u,18)^(u>>>3),s1=rr(v,17)^rr(v,19)^(v>>>10);W[i]=(W[i-16]+s0+W[i-7]+s1)>>>0;}
 let [a,b,c,d,e,f,g,h]=H;
 for(let i=0;i<64;i++){let S1=rr(e,6)^rr(e,11)^rr(e,25),ch=(e&f)^(~e&g),T1=(h+S1+ch+K[i]+W[i])>>>0,S0=rr(a,2)^rr(a,13)^rr(a,22),maj=(a&b)^(a&c)^(b&c),T2=(S0+maj)>>>0;h=g;g=f;f=e;e=(d+T1)>>>0;d=c;c=b;b=a;a=(T1+T2)>>>0;}
 for(let [i,v] of [a,b,c,d,e,f,g,h].entries())H[i]=(H[i]+v)>>>0;
 }return H.map(x=>x.toString(16).padStart(8,'0')).join('');
}

let pole=q5Polish(18,-3637000000000n,350);if(pole.r.bad||sha256Ascii(JSON.stringify(pole.q))!=="54769ab63e4ace1ab59118b7ff4f664a183cd387d36b446d840f21d25150ccb5")throw Error("pole");console.log(JSON.stringify(pole.r));
let a=relativeCandidate(17,110);if(sha256Ascii(JSON.stringify(a.q))!=="c4a70eb4d8913ea161310272c1a2c370baf6473bf2f71181e1266e1e66cb34f6")throw Error("Gen17 q");console.log(JSON.stringify(relativeExact(relativeGraph(17),a.q,-3640000000000n)));
let selected=[];for(let [j,cap,hash,sh]of [[1,40000,"5cba64ab3c7cb0b473002c82357aa479354fc09702aa9e23befcb3e932cb4081","c053051ea21578e634706837e3c1ca3e0792a4b8da1b591fa5c17399a7428fa9"],[2,70000,"46ad208c74bf547995667c997b25fb65c114e7856e0a04c3f3ebee9a209d0948","e817733589cac2f753e767f84e63e1b6756a1076b9a71e93fbfff546c048ef18"],[3,100000,"546f7497bd2b4e4437b308aba1be0a7800c9297d6f6388c41d9d3682631a206a","60fd45176dedf34f84bc027dddf9cb5bb97a8be955b2ac81a3fdd0ab2a7bf0ff"]]){a=adaptiveStep(17,selected,a.q,cap,75);selected=a.selected;if(sha256Ascii(JSON.stringify(a.q))!==hash||sha256Ascii(JSON.stringify(selected))!==sh)throw Error("adaptive"+j);console.log(JSON.stringify(a.proof));}

a=adaptiveStep(17,selected,a.q,140000,75);if(sha256Ascii(JSON.stringify(a.q))!=="f2235543a6107b3b02e9d4c0131e883103f2f3f0daf3abcdb6acd0e09ed3a7af"||sha256Ascii(JSON.stringify(a.selected))!=="32fcaae2fbbfca08362654ba88e955d2f58fbcc25515b47e45ed1f43c5699c28")throw Error("Ad4 hash");console.log(JSON.stringify(a.proof));
let fine=q5Polish(18,-3635920000000n,900);if(fine.r.bad||sha256Ascii(JSON.stringify(fine.q))!=="b1416441d9d94a118d8abe26e617101ee703f4de61538f8008cffb262e964d15")throw Error("fine pole");console.log(JSON.stringify(fine.r));
const Z=BigInt(a.proof.Z),H=BigInt(a.proof.H),R=BigInt(a.proof.R),B=2n*D,p=-3635920000000n,pn=p*B*Z-D*H,Tn=p*B*H-D*R,Td=B*pn,lower=-((-D*Tn+Td-1n)/Td),upper=BigInt(a.proof.U);
if(pn<=0n||String(lower)!=="-3655255847101"||String(upper-lower)!=="999223022")throw Error("final Temple");
let Delta=p-upper,c=43000000000n,pden=Delta-2n*D-upper,vac=Delta*D/pden,gap=Delta*Delta*c/((Delta+c)*pden);
if(String(vac)!=="10962990613"||String(gap)!=="140927909")throw Error("global gap");
console.log(JSON.stringify({lower:String(lower),upper:String(upper),width:String(upper-lower),vacuum:String(vac),globalGap:String(gap)}));
