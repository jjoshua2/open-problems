function verify(qs,prior){
  const N=16,S=65536,F=10n**18n,T=10n**12n,old=10n**15n;
  const pop=new Uint8Array(S);
  for(let x=1;x<S;x++)pop[x]=pop[x>>1]+(x&1);
  const perms=[];
  for(let tr=0;tr<2;tr++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)perms.push(Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(tr)[x,y]=[y,x];if(a)x=3-x;if(b)y=3-y;return 4*y+x;}));
  const canonical=x=>Math.min(...perms.map(p=>{let z=0;for(let k=0;k<16;k++)if(x&(1<<k))z|=1<<p[k];return z;}));
  const rep=new Map,ori=new Int32Array(S),orbits=[];
  for(let x=0;x<S;x++){let c=canonical(x);if(!rep.has(c)){rep.set(c,rep.size);orbits.push(0);}ori[x]=rep.get(c);orbits[ori[x]]++;}
  if(rep.size!==8548)throw Error("D4 count");
  const edges=[];
  for(let y=0;y<4;y++)for(let x=0;x<4;x++){let i=y*4+x;if(x<3)edges.push((1<<i)^(1<<(i+1)));if(y<3)edges.push((1<<i)^(1<<(i+4)));}
  function sqrt(n){if(n<0n)throw Error("negative root");if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b;}}
  function fl(a,b){if(b<=0n)throw Error("bad denominator");return a>=0n?a/b:-((-a+b-1n)/b);}
  const ce=(a,b)=>-fl(-a,b);
  function roots(a,b){let z=sqrt(a/b);return[z,z*z*b===a?z:z+1n];}
  const sf=(x)=>{let sign=x<0n?"-":"";let a=x<0n?-x:x;let st=a.toString().padStart(19,"0");return sign+st.slice(0,-18)+"."+st.slice(-18);};
  const pair=(a,b)=>[sf(a),sf(b)];
  const orbc=[[0,3,12,15],[1,2,4,7,8,11,13,14],[5,6,9,10]];
  const results=[];
  for(let j=0;j<2;j++){
    const h2=j?6:2;
    const full=Array.from({length:2},(_,p)=>Array.from({length:S},(_,x)=>BigInt(qs[2*j+p].q[ori[x]])));
    const res=[];
    for(let p=0;p<2;p++){
      let n=0n,h=0n,k=0n,rows=0;
      for(let x=0;x<S;x++){let u=full[p][x];if((pop[x]&1)!==p){if(u!==0n)throw Error("wrong parity");continue;}if(u<=0n)throw Error("nonpositive");let v=-BigInt(h2*(16-2*pop[x]))*u;for(let b of edges)v-=2n*full[p][x^b];n+=u*u;h+=u*v;k+=v*v;rows++;}
      const ref=prior.res[2*j+p],L=BigInt(ref.L),d=n*k-h*h,dist=2n*n*L-h*T;
      if(n!==BigInt(ref.N)||h!==BigInt(ref.H)||k!==BigInt(ref.K)||d!==BigInt(ref.delta)||dist!==BigInt(ref.dist)||rows!==ref.rows||d<0n||dist<=0n)throw Error("prior residual mismatch");
      const err=roots(2n*d*T*T*F*F,dist*dist)[1];
      if(ce(err*old,F)>BigInt(ref.er))throw Error("prior error mismatch");
      res.push({n,err,rows,h,k,d,dist,L});
    }
    const [e,o]=full, C=Array(16).fill(0n),D=Array(16).fill(0n);
    for(let x=0;x<S;x++)for(let i=0;i<16;i++){
      if(pop[x]&1)D[i]+=o[x]*e[x^(1<<i)];else C[i]+=e[x]*o[x^(1<<i)];
    }
    if(C.some((c,i)=>c!==D[i]))throw Error("reverse");
    for(let orb of orbc)if(orb.some(i=>C[i]!==C[orb[0]]))throw Error("D4 amplitudes");
    const cross=C.reduce((a,b)=>a+b);
    if(cross!==BigInt(prior.final.out[j].cross))throw Error("aggregate cross mismatch");
    const no=res[0].n*res[1].n,err=res[0].err+res[1].err;
    const amps=C.map(c=>{let [a,b]=roots(c*c*F*F,no);return [a-err,b+err];});
    if(amps.some(x=>x[0]<=0n||x[1]>F))throw Error("amplitude bounds");
    let aa=amps.map(([a,b])=>[fl(a*a,F),ce(b*b,F)]);
    const aggregate=roots(cross*cross*F*F,256n*no),uniform=[aggregate[0]-err,aggregate[1]+err];
    if(fl(uniform[0]*old,F)<BigInt(prior.final.out[j].amp[0])||ce(uniform[1]*old,F)>BigInt(prior.final.out[j].amp[1]))throw Error("uniform interval not nested");
    const [c,b,m]=[amps[0],amps[1],amps[5]],ratio=[fl(m[0]*F,c[1]),ce(m[1]*F,c[0])];
    const total=aa.reduce((z,a)=>[z[0]+a[0],z[1]+a[1]],[0n,0n]);
    let shares=orbc.map(orb=>{let w=orb.reduce((z,i)=>[z[0]+aa[i][0],z[1]+aa[i][1]],[0n,0n]),other=orbc.filter(x=>x!==orb).flat().reduce((z,i)=>[z[0]+aa[i][0],z[1]+aa[i][1]],[0n,0n]);return [fl(F*w[0],w[0]+other[1]),ce(F*w[1],w[1]+other[0])];});
    const cl=orbc.map(orb=>({sites:orb,amplitude:pair(...amps[orb[0]]),localPoleFraction:pair(...aa[orb[0]]),intensityShare:pair(...shares[orbc.indexOf(orb)])}));
    results.push({h2,res:res.map(z=>Object.fromEntries(Object.entries(z).map(([k,v])=>[k,String(v)]))),C:C.map(String),reverseMatched:true,cross:String(cross),transitionLinks:32768*16,local:cl,ratio:pair(...ratio),uniform:pair(...uniform),uniformBoundPrior:prior.final.out[j].amp,totalLocalIntensity:pair(...total),gates:{ratioLo:String(ratio[0]),ratioHi:String(ratio[1]),centerShareLo:String(shares[2][0]),cornerShareHi:String(shares[0][1])}});
  }
  const v=results[1].gates,w=results[0].gates;
  const g={ratioGe15:BigInt(v.ratioLo)*2n>=3n*F,ratioDiffGe02:BigInt(v.ratioLo)-BigInt(w.ratioHi)>=F/5n,centerShareGtThird:3n*BigInt(v.centerShareLo)>F,cornerShareLtFifth:5n*BigInt(v.cornerShareHi)<F,uniformControlShare:pair(F/4n,F/4n),uniformControlRatio:pair(F,F)};
  return {F:String(F),D4orbits:rep.size,edges:edges.length,orbitsTotal:orbits.reduce((a,b)=>a+b),results,g};
}