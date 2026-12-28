function angular(nodes,q1,q2,F0){
const S=10n**36n,E=10n**12n,Q=10n**10n,Qold=10n**8n,LC=25600n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,root=x=>{if(!x)return 0n;let n=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let z=(n+x/n)/2n;if(z>=n)return n;n=z}},ru=x=>{let n=root(x);return n*n===x?n:n+1n},max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
 // Integrate product of affine radial amplitudes exactly by endpoint mass moments.
 let U=Array(320).fill(0n),V=Array(320).fill(0n),X=Array(320).fill(0n);q1=q1.map(BigInt);q2=q2.map(BigInt);
 for(let i=0;i<nodes.length-1;i++){let l=BigInt(nodes[i]),r=BigInt(nodes[i+1]),h=r-l;if(LC%(h*h))throw Error("mass denom");for(let j=Number(l/500n);BigInt(j)*500n<r;j++){let a=max(l,BigInt(j)*500n),b=min(r,BigInt(j+1)*500n),u=q1[i]*h+(q1[i+1]-q1[i])*(a-l),v=q1[i]*h+(q1[i+1]-q1[i])*(b-l),x=q2[i]*h+(q2[i+1]-q2[i])*(a-l),y=q2[i]*h+(q2[i+1]-q2[i])*(b-l),w=(b-a)*LC/(h*h);U[j]+=w*(u*u+u*v+v*v);V[j]+=w*(x*x+x*y+y*y);X[j]+=w*(2n*u*x+u*y+v*x+2n*v*y)}}
 let n1=U.reduce((s,x)=>s+x),n2=V.reduce((s,x)=>s+x),mix=X.reduce((s,x)=>s+x),den=[32n*(4n*n1*n2+mix*mix),32n*(4n*n1*n2-mix*mix)],sumA=[0n,0n],sumK=[0n,0n],boxA=[0n,0n],boxK=[0n,0n],mass=[0n,0n],rad=[new Map,new Map],ang=[new Map,new Map],count=0,clip=0,s=9443000000n,add=(m,k,w)=>m.set(k,(m.get(k)||0n)+w);
 let f=i=>max(-56n,56n-BigInt(i)),fOld=i=>ce(f(i)*E,392n);
 // integer corners in units d²*1024. Convex quadratic in each radial coordinate, so maximum corners.
 function corners(i,j,m){let a=BigInt(i),b=BigInt(j),x=a+1n,y=b+1n,t=BigInt(m);return max(max(16n*(a*a+b*b)-2n*t*a*b,16n*(a*a+y*y)-2n*t*a*y),max(16n*(x*x+b*b)-2n*t*x*b,16n*(x*x+y*y)-2n*t*x*y))}
 for(let i=0;i<320;i++)for(let j=i;j<320;j++){let w0=2n*(U[i]*V[j]+U[j]*V[i]),cross=X[i]*X[j],mult=i===j?1n:2n,w=[mult*(w0+cross),mult*(w0-cross)];if(w.some(x=>x<0n))throw Error("weight");
 let fi=f(i)+f(j),fold=fOld(i)+fOld(j),wr=max(0n,8n*E/BigInt(i+j+2)-fold)/100000000n;for(let k=0;k<2;k++)add(rad[k],wr,32n*w[k]);
 let yl=corners(i,j,-16);for(let m=-16;m<16;m++){let yr=corners(i,j,m+1),dOld=root(ce(yl*Qold*Qold,1024n))+1n,wa=max(0n,E*Qold/dOld-fold)/100000000n;for(let k=0;k<2;k++)add(ang[k],wa,w[k]);
 // Exact f numerator /392, s numerator/E. Work in common denominator392E.
 let dH=ru(ce(yl*Q*Q,1024n)),dL=root(yr*Q*Q/1024n),cA=392n*s-fi*E,cK=392n*s-2n*fi*E,aD=392n*E*Q+cA*dH,kD=784n*E*Q+cK*dH;
 let av=S,kv=S,da=0n,dk=0n;
 if(aD<=392n*s*dH)clip++;else{if(kD<=0n||yl<yr)throw Error("positive");av=ce(392n*s*dH*S,aD);kv=ce(aD*S,kD);
 let maxA=392n*E*Q+cA*(cA>=0n?dH:dL),maxK=784n*E*Q+cK*(cK>=0n?dH:dL);
 // derivative of A,K wrt physical d², lower bound common numerator.
 let nu=392n*392n*s*E*Q**3n*S;da=nu/(2n*dH*maxA*maxA);dk=nu/(2n*dH*maxK*maxK)}
 for(let k=0;k<2;k++){mass[k]+=w[k];boxA[k]+=av*w[k];boxK[k]+=kv*w[k];sumA[k]+=av*w[k]-da*(yl-yr)*w[k]/2048n;sumK[k]+=kv*w[k]-dk*(yl-yr)*w[k]/2048n;}yl=yr;count++}}
 if(mass.some((x,k)=>x!==den[k]))throw Error("mass");
 const F=BigInt(F0),ell=S-F,delta=17970000000n,gate=(a,b,k,gap)=>{let AA=ce(a,den[k]),KK=ce(b,den[k]),xx=max(0n,root((S-AA)*F)-ru(AA*ell)),hell=S-xx*xx/S,tv=min(S,AA+ru(ell*S)),nest=min(S,2n*S-F*S/KK),best=min(hell,min(tv,nest));return{a:AA,k:KK,hell,tv,nest,test:ce(delta*best,gap),pass:delta*best<=gap*S}};
 let arms=[];for(let e of [-710000000000n,-707909000000n])for(let [mode,hh]of [["radial",rad],["angular",ang]])for(let k=0;k<2;k++){let a=0n,b=0n,gap=-698466000000n-e;for(let [x,w]of hh[k]){let av=ce(gap*S,gap+x*100000000n);a+=av*w;b+=ce(S*S,2n*S-av)*w}arms.push({e,mode,k,...gate(a,b,k,gap)})}
 return JSON.parse(JSON.stringify({count,clip,den,n1,n2,mix,radBins:rad.map(x=>x.size),angBins:ang.map(x=>x.size),arms,box:[0,1].map(k=>gate(boxA[k],boxK[k],k,s)),integrated:[0,1].map(k=>gate(sumA[k],sumK[k],k,s))},(_,v)=>typeof v==="bigint"?String(v):v))}
