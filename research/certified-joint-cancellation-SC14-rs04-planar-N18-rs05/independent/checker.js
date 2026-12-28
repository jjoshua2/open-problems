function peer(anchors,scHF){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 class R{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} plus(x){return new R(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new R(-this.a,this.b)} sub(x){return this.plus(x.neg())} mul(x){return new R(this.a*x.a,this.b*x.b)} div(x){return new R(this.a*x.b,this.b*x.a)} cmp(x){let n=this.a*x.b-x.a*this.b;return n<0n?-1:n>0n?1:0} tick(d,up=false){let a=this.a*10n**BigInt(d),b=this.b;if(up)return -this.neg().tick(d);return a<0n?-((-a+b-1n)/b):a/b} str(){return this.a+'/'+this.b}}
 const q=(a,b)=>new R(a,b),D=10n**24n,z=q(0),one=q(1),max=(a,b)=>a.cmp(b)>0?a:b,min=(a,b)=>a.cmp(b)<0?a:b,ext=x=>[x.reduce(min),x.reduce(max)],tick=(a,d)=>ext(a).map((x,i)=>String(x.tick(d,!!i))),isqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
 let out=[];
 for(let dim of [3,2]){
 let a=anchors.find(r=>r.d===dim),mom=[];for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=dim===3?-1:0;k<=(dim===3?1:0);k++)if(dim===2||i*i+j*j+k*k<=1)mom.push([i,j,k]);
 let K=2*mom.reduce((s,v)=>s+v.reduce((a,b)=>a+b*b,0),0),hist={},sum=[z,z];
 for(let x of mom)for(let y of mom){let d=x.reduce((s,v,i)=>s+(v-y[i])**2,0);if(!d)continue;hist[d]=(hist[d]||0)+1;let den=isqrt(BigInt(d)*D*D),du=den*den===BigInt(d)*D*D?den:den+1n,p=dim===3?2n:1n;sum[0]=sum[0].plus(q(a.vl,p===2n?BigInt(d)*D:du));sum[1]=sum[1].plus(q(a.vu,p===2n?BigInt(d)*D:den))}
 let th=a.kap.map(x=>q(x,D).mul(q(K,100))),s=dim===3?q(4,10):q(5,10),directHF=[th[0].plus(q(a.self[0],D).sub(sum[1]).mul(s.div(q(10)))),th[1].plus(q(a.self[1],D).sub(sum[0]).mul(s.div(q(10))))]; // s² E_HF: .01 Kκ + .1*s V(.1)
 let fh,tl, rdata;
 if(dim===3){fh=scHF[1].HF.map(x=>q(x,10n**12n).mul(s.mul(s)));tl=th;rdata={L:q(79089165438728n,10n**12n),U:[79481728697708n,79492678531535n],a:q(3,10),b:q(6,10),da:q(149455140921295n,10n**12n),db:q(30405949635579n,10n**12n)}}
 else{let hx=sum.map((x,i)=>q(x.tick(24,!!i),D)); // independent sum exact rational, tighter than per-bin rounding; allow author per-bin intervals
 fh=directHF.map((x,i)=>q(x.tick(24,!!i),D));tl=th.map((x,i)=>q(x.tick(24,!!i),D));rdata={L:q(2582766,1000000),U:[9114238202352n,9128678535902n],a:q(1,10),b:q(1),da:q(72169,100),db:q(-8042544,1000000)}}
 // Vertical slice: t lower = max(Pauli, (s Fa-aF)/(s-a)); t upper=(bF-s Fb)/(b-s)
 let {L,U,a:ra,b:rb,da,db}=rdata,Fa=ra.mul(ra).mul(da),Fb=rb.mul(rb).mul(db),ff=s.mul(s),fl=L.mul(ff),ar=ra.div(s.sub(ra)),ac=s.mul(Fa).div(s.sub(ra)),br=rb.div(rb.sub(s)),bc=s.mul(Fb).neg().div(rb.sub(s));
 let rows=[];for(let u of U){let fu=q(u,10n**12n).mul(ff),xs=[fl,fu,ac.sub(tl[0]).div(ar)],v=[];for(let F of xs){if(F.cmp(fl)<0||F.cmp(fu)>0)continue;let lo=max(tl[0],ac.sub(ar.mul(F))),hi=br.mul(F).plus(bc);if(lo.cmp(hi)>0)throw Error('empty');for(let T of [lo,hi])if(!v.some(([f,t])=>F.cmp(f)===0&&T.cmp(t)===0))v.push([F,T])}
 // extra vertex on collinear upper edge at lower break is harmless: verify all actual extrema.
 let vals={t:[],v:[],A:[],delta:[],B:[],ratio:[]};for(let [F,T] of v){vals.t.push(T);vals.v.push(F.sub(T).div(s));for(let H of tl)for(let J of fh){let A=max(z,T.sub(H)),d=J.sub(F);if(d.cmp(z)<=0)throw Error('nonpositive');let B=A.plus(d);for(let [k,x]of Object.entries({A,delta:d,B,ratio:A.div(B)}))vals[k].push(x)}}
 let [al,au]=ext(vals.A),[dl,du]=ext(vals.delta),ind=[al.div(al.plus(du)),au.div(au.plus(dl))],gain=ext(vals.ratio)[0].sub(ind[0]),n=dim===3?24:30;
 let res=Object.fromEntries(Object.entries(vals).map(([k,a])=>[k,tick(a,n)]));res.ind=tick(ind,n);res.gain=tick([gain],n);res.physical=Object.fromEntries(['t','v','A','delta','B'].map(k=>[k==='t'?'T':k==='v'?'V':k,tick(vals[k].map(x=>x.div(k==='v'?s:ff)),n)]));rows.push({u:String(u),v:v.map(x=>x.map(y=>y.str())),res})}
 out.push({dim,K,hist,exchange:tick(sum,24),directHF:tick(directHF.map(x=>x.div(ff)),24),th:tick(th,24),fh:tick(fh,24),rows})
 }return out
}
// Usage: peer(anchors.rows,scHF) supplied frozen JSON literal inputs.
