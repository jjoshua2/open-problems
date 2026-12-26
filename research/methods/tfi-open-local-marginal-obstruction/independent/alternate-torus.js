function alternateTorus(W){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{if(b<=0n)throw Error('den');let g=gcd(a,b);return [a/g,b/g]},str=v=>v.join('/'),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
 function moments(a,b,raw){const n=a*b,size=2**n;if(raw.length!==size)throw Error('dim');let q=raw.map(BigInt),G=q.reduce((s,v)=>s+v*v,0n);if(G<=0n)throw Error('norm');let site=[],hx=[],vy=[];
 for(let y=0;y<b;y++)for(let x=0;x<a;x++){let i=y*a+x,j=y*a+(x+1)%a,k=((y+1)%b)*a+x;let X=0n,Zx=0n,Zy=0n;
 for(let m=0;m<size;m++){const bit=i=>Math.floor(m/2**i)%2;let z=q[m]**2n;if(bit(i)===0)X+=2n*q[m]*q[m+2**i];Zx+=bit(i)===bit(j)?z:-z;Zy+=bit(i)===bit(k)?z:-z;}
 site.push(X);hx.push(Zx);vy.push(Zy);}
 const sum=a=>a.reduce((s,v)=>s+v,0n),X=sum(site),Zx=sum(hx),Zy=sum(vy),den=BigInt(n)*G;
 // Explicit torus orbit expectation after each origin translation;
 // square D4 also exchanges horizontal/vertical.
 let orbitCount=0;
 for(let i=0;i<n;i++){const x=i%a,y=Math.floor(i/a);let xx=0n,zzx=0n,zzy=0n;
  for(let dx=0;dx<a;dx++)for(let dy=0;dy<b;dy++){let k=((y+dy)%b)*a+(x+dx)%a;xx+=site[k];zzx+=hx[k];zzy+=vy[k];orbitCount++;}
  if(xx!==X||zzx!==Zx||zzy!==Zy)throw Error('twirl translation');
 }
 let d4Checks=0;if(a===b){
  for(let y=0;y<b;y++)for(let x=0;x<a;x++)for(let axis of [0,1]){
   let sumZ=0n;
   for(let ex of [-1,1])for(let ey of [-1,1])for(let sw of [false,true])for(let dx=0;dx<a;dx++)for(let dy=0;dy<b;dy++){
    const wrap=v=>(v%a+a)%a,F=(x,y)=>[(wrap(ex*(sw?y:x)+dx)),(wrap(ey*(sw?x:y)+dy))],P=F(x,y),Q=F(x+(axis===0?1:0),y+(axis===1?1:0));
    let ux=P[0],uy=P[1],v=0n;
    if(P[1]===Q[1]){if((P[0]+1)%a!==Q[0])ux=Q[0];v=hx[ux+a*uy]}else if(P[0]===Q[0]){if((P[1]+1)%b!==Q[1])uy=Q[1];v=vy[ux+a*uy]}else throw Error('not axial');sumZ+=v;d4Checks++;
   }
   if(sumZ!==4n*(Zx+Zy))throw Error('D4 axis average');
  }
 }
 return {n,a,b,G:String(G),X:String(X),Zx:String(Zx),Zy:String(Zy),den:String(den),orbitCount,d4Checks,site:site.map(String),hx:hx.map(String),vy:vy.map(String)};
 }
 const m=[moments(3,3,W['3x3']),moments(4,3,W['4x3']),moments(4,3,W['4x3-aniso'])],P={8:F(-15834371n,5000000n),10:F(-31735987n,10000000n)},out=[];
 for(let M of m.slice(0,2))for(let L of [8,10]){
  let den=BigInt(M.den),X=BigInt(M.X),Zx=BigInt(M.Zx),Zy=BigInt(M.Zy),n=BigInt(L),num=-3n*n*n*X-n*(n-1n)*(Zx+Zy),per=F(num,den*n*n);
  out.push({a:M.a,b:M.b,L,num:String(num),den:String(den),per:str(per),prior:str(P[L]),ceilingBelowPrior:cmp(per,P[L])<0n});
 }
 let [A,B]=m.slice(1),DA=BigInt(A.Zx)-BigInt(A.Zy),DB=BigInt(B.Zx)-BigInt(B.Zy);if(!(DA<0n&&DB>0n))throw Error('mixture crossing');let d=DB*BigInt(A.den)-DA*BigInt(B.den),x=DB*BigInt(A.X)-DA*BigInt(B.X),zx=DB*BigInt(A.Zx)-DA*BigInt(B.Zx),zy=DB*BigInt(A.Zy)-DA*BigInt(B.Zy);
 if(zx!==zy)throw Error('not isotropic');let alpha=F(DB*BigInt(A.den),d);if(alpha[0]<=0n||alpha[0]>=alpha[1])throw Error('mixture invalid');
 const mix=[];for(let L of [8,10]){let n=BigInt(L),num=-3n*n*n*x-2n*n*(n-1n)*zx,per=F(num,d*n*n),target=F(P[L][0]*1000n+5n*P[L][1],1000n*P[L][1]);mix.push({L,num:String(num),den:String(d),per:str(per),target:str(target),materialPossible:cmp(per,target)>=0n});}
 return {moments:m,ceilings:out,mixture:{alpha:str(alpha),oppositeSigns:[String(DA),String(DB)],x:str(F(x,d)),z:str(F(zx,d)),rows:mix}};
}