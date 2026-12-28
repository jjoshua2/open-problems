function audit(ref){
 const S=10n**64n,old=10n**50n,ratio=S/old,D=2048n;
 const fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b);},ce=(a,b)=>-fl(-a,b);
 const P=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],plus=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],minus=(x,y)=>plus(x,neg(y)),times=(x,y)=>{let z=x.flatMap(a=>y.map(b=>a*b));return [fl(z.reduce((a,b)=>a<b?a:b),S),ce(z.reduce((a,b)=>a>b?a:b),S)];},divide=(x,y)=>{if(y[0]<=0n)throw Error("positive divisor");let a=x.flatMap(v=>y.map(w=>fl(v*S,w))),b=x.flatMap(v=>y.map(w=>ce(v*S,w)));return[a.reduce((a,b)=>a<b?a:b),b.reduce((a,b)=>a>b?a:b)];},sq=x=>times(x,x);
 const sf=x=>{let sign=x<0n?"-":"";let a=x<0n?-x:x;let st=a.toString().padStart(65,"0");return sign+st.slice(0,-64)+"."+st.slice(-64);};
 function inside(x,y,label){let a=BigInt(y[0])*ratio,b=BigInt(y[1])*ratio;if(x[0]<a||x[1]>b)throw Error("not contained "+label+" "+x+" "+y);return true;}
 function root(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
 function arctan(d,n){let z=P(0);for(let j=0;j<n;j++)z=plus(z,P(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1)));let rem=ce(S,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1));return n%2?[z[0]-rem,z[1]]:[z[0],z[1]+rem];}
 // π/4=atan(1/2)+atan(1/3), arctangent addition positive and sum <π/2.
 const pi=times(P(4),plus(arctan(2,160),arctan(3,100)));
 const gamma=divide(P(4),[root(pi[0]*S),root(pi[1]*S)+1n]);inside(pi,ref.pi,"pi");inside(gamma,ref.gamma,"gamma");
 const fact=n=>{let z=1n;for(let j=2;j<=n;j++)z*=BigInt(j);return z;},bin=(n,k)=>fact(n)/fact(k)/fact(n-k),df=n=>{let z=1n;for(let j=n;j>=1;j-=2)z*=BigInt(j);return z;};
 const basis=[];
 for(let nx=0;nx<=3;nx++)for(let ny=0;ny<=3;ny++)for(let yx=0;yx<=3;yx++)for(let yy=0;yy<=3;yy++){let n=nx+ny+yx+yy;if(n!==1&&n!==3||(nx+ny)%2===0)continue;let idx=[nx,ny,yx,yy],norm=2n**BigInt(n)*idx.reduce((p,k)=>p*fact(k),1n);basis.push({idx,n,norm:String(norm),H0:4*(n+3)});}
 basis.sort((a,b)=>a.n-b.n||a.idx[0]-b.idx[0]||a.idx[1]-b.idx[1]||a.idx[2]-b.idx[2]||a.idx[3]-b.idx[3]);
 if(JSON.stringify(basis)!==JSON.stringify(ref.basis.map(x=>({idx:x.idx,n:x.n,norm:x.norm,H0:x.H0}))))throw Error("basis");
 const H=n=>{let p=Array(n+1).fill(0n);for(let k=0;k<=Math.floor(n/2);k++)p[n-2*k]=(k%2?-1n:1n)*fact(n)/fact(k)/fact(n-2*k)*2n**BigInt(n-2*k);return p;};
 const product=(p,q)=>{let out=Array(p.length+q.length-1).fill(0n);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)out[i+j]+=p[i]*q[j];return out;};
 let keys=[],idx=new Map(),polys=[];
 for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let p=basis[i].idx.map((n,k)=>product(H(n),H(basis[j].idx[k]))),ts=[];
 for(let a=0;a<p[0].length;a++)for(let b=0;b<p[1].length;b++)for(let c=0;c<p[2].length;c++)for(let d=0;d<p[3].length;d++){let w=p[0][a]*p[1][b]*p[2][c]*p[3][d];if(!w||(a+c)%2||(b+d)%2)continue;if((a+b)%2)throw Error("X parity");let key=[a,b,c,d].join(",");if(!idx.has(key)){idx.set(key,keys.length);keys.push([a,b,c,d]);}ts.push([idx.get(key),w]);}
 polys.push({i,j,ts});}
 if(JSON.stringify(keys)!==JSON.stringify(ref.keys)||polys.some((p,i)=>JSON.stringify(p.ts.map(([k,w])=>[k,String(w)]))!==JSON.stringify(ref.polys[i].terms)))throw Error("polynomial mismatch");
 const bins=[];for(let j=1;j<=88;j++)bins.push(j<=64?[j,1]:[64+8*(j-64),8]);
 // All ordered Cartesian exponential pairs independently aggregate. Collapse ± off-diagonal only AFTER explicit enumeration; X parity even makes combined sqrt3 signs even.
 const nodes=bins.flatMap(([j,w])=>[[4*j*j,0,0,w],[j*j,3*j*j,j*j,w],[j*j,3*j*j,-j*j,w]]);
 const agg=(m)=>{let map=new Map;const add=(a,b,c,w)=>{let k=[a,b,Math.abs(c)].join(",");map.set(k,(map.get(k)||0)+w);};if(m===1){for(let x of nodes)add(...x)}else for(let x of nodes)for(let y of nodes)add(x[0]+y[0],x[1]+y[1],x[2]+y[2],x[3]*y[3]);return map;};
 // Explicit pairing combinatorics instead of recursion: for each k cross covariances, multiplicity C(a,k) C(b,k) k! (a-k-1)!! (b-k-1)!!. Each term sqrt(3)^k; factored parity is common across all terms.
 function calc(map,weightDen){let out=keys.map(()=>[0n,0n]),weight=0,n=0;
 for(let [key,w] of map){let [xx,yy,xy]=key.split(",").map(BigInt);xx+=D;yy+=D;let det=xx*yy-3n*xy*xy;if(det<=0n)throw Error("Gaussian PSD"); const cov=[1024n*yy,1024n*xx,-1024n*xy],cache={};
 const mm=(a,b)=>{let k0=a+","+b;if(k0 in cache)return cache[k0];let sum=0n;for(let k=0;k<=Math.min(a,b);k++){if((a-k)%2||(b-k)%2)continue;sum+=bin(a,k)*bin(b,k)*fact(k)*df(a-k-1)*df(b-k-1)*cov[0]**BigInt((a-k)/2)*cov[1]**BigInt((b-k)/2)*cov[2]**BigInt(k)*3n**BigInt(Math.floor(k/2));}cache[k0]=sum;return sum;};
 for(let i=0;i<keys.length;i++){let [a,b,c,d]=keys[i],extra=(a%2&&b%2)?3n:1n,num=D*D*BigInt(w)*mm(a,c)*mm(b,d)*extra,den=det**BigInt(1+(a+b+c+d)/2)*BigInt(weightDen);out[i]=plus(out[i],P(num,den));}weight+=w;n++;}
 return {out,weight,unique:n};}
 const a=calc(agg(1),32),b=calc(agg(2),1024);
 if(a.weight!==768||b.weight!==589824||a.unique!==176||b.unique!==18188)throw Error("weights");
 for(let [m,r] of [[a,ref.m1],[b,ref.m2]])m.out.forEach((x,i)=>inside(x,r.out[i],"moment "+i));
 function matrix(m){let out=Array.from({length:12},()=>Array(12));for(let {i,j,ts} of polys){let v=P(0);for(let [k,w]of ts)v=plus(v,times(P(w),m.out[k]));out[i][j]=out[j][i]=v;}return out;}
 const M=matrix(a),M2=matrix(b),I=matrix(calc(new Map([["0,0,0",1]]),1));
 for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let v=P(i===j?BigInt(basis[i].norm):0);if(I[i][j][0]!==v[0]||I[i][j][1]!==v[1])throw Error("Gram");inside(M[i][j],ref.M[i][j],"M "+i+","+j);inside(M2[i][j],ref.M2[i][j],"M2 "+i+","+j);}
 const B=Array.from({length:12},()=>Array(12));
 for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let z=M2[i][j];for(let k=0;k<12;k++)z=minus(z,divide(times(M[i][k],M[k][j]),P(basis[k].norm)));B[i][j]=B[j][i]=times(divide(P(16),pi),z);inside(B[i][j],ref.B[i][j],"cross "+i+","+j);}
 // Alternate direct alternating series at nonnegative x<=1/2 and repeated squaring.
 function expneg(n,d){let k=0;while(2n*n>d){d*=2n;k++;}let term=P(1),sum=P(1);for(let j=1;j<=120;j++){term=times(term,P(n,d*BigInt(j)));sum=j%2?minus(sum,term):plus(sum,term);}let rem=times(term,P(n,d*121n));sum=[sum[0]-rem[1],sum[1]];while(k--)sum=sq(sum);return sum;}
 let mu=P(0),slope=P(0);
 for(let [j,w]of bins){let v=BigInt(j*j),e=expneg(10n*v,1024n),term=times(P(3*w,32),e);mu=plus(mu,term);slope=plus(slope,times(term,P(v,1024n)));}
 mu=times(gamma,mu);slope=times(gamma,slope);let cond=minus(P(1,8),slope),pole=plus(P(121,4),plus(mu,times(P(10),slope)));
 inside(mu,ref.mu,"mu");inside(slope,ref.slope,"slope");inside(cond,ref.condition,"reserve");inside(pole,ref.poleRad,"pole");if(cond[0]<=0n||pole[0]<BigInt(ref.poleRad[0])*ratio)throw Error("pole validity");
 // Evaluate exact same fixed conservative comparator using original outward lower endpoints; Schur-complement elimination rather than original LDL row recurrence.
 let gates=[];
 for(let t=0;t<4;t++){let r=ref.gates[t],target=P(r.target,10000000),qgap=BigInt(r.Qgap[0])*ratio,den=[qgap,qgap],A=Array.from({length:12},()=>Array(12));
 if(qgap<=0n)throw Error("gap");
 for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let v=minus(times(gamma,M[i][j]),divide(B[i][j],den));if(i===j)v=plus(v,times(minus(P(basis[i].H0),target),P(basis[i].norm)));A[i][j]=A[j][i]=v;inside(v,r.A[i][j],"Schur "+t+","+i+","+j);}
 let K=A.map(row=>row.map(x=>x.slice())),piv=[],bad=-1;
 for(let i=0;i<12;i++){let d=K[i][i];piv.push(d);inside(d,r.ld.piv[i],"pivot "+t+","+i);if(d[1]<0n){bad=i;break;}if(d[0]<=0n)throw Error("straddle");for(let j=i+1;j<12;j++)for(let k=j;k<12;k++){let v=minus(K[k][j],divide(times(K[k][i],K[j][i]),d));K[k][j]=K[j][k]=v;}}
 if(bad!==r.ld.index)throw Error("pivot index");gates.push({target:r.target,bad,piv:piv.map(v=>v.map(sf))});
 }
 return {scale:String(S),basis,keys,weightedTerms:[a.unique,b.unique],weights:[a.weight,b.weight],allGram:true,momentContained:60,matrixContained:3*78,SchurContained:4*78,mu:mu.map(sf),slope:slope.map(sf),margin:cond.map(sf),pole:pole.map(sf),gates};
}