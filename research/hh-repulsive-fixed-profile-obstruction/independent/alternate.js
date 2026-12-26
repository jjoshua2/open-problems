// Independent actual-g local finite Fock Rayleigh and literal clipped/signed cover.
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let t=String(s);if(t.includes('/'))return q(...t.split('/'));let[a,b='']=t.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),sum=a=>a.reduce(A,q(0)),eq=(a,b)=>C(a,b)===0n;
function ck(x,m){if(!x)throw Error(m);}
const pc=x=>{let n=0;while(x){n+=x&1;x>>>=1;}return n;};
function apply(mask,from,to){if(!(mask&(1<<from))||(mask&(1<<to)))return null;let s=(-1)**pc(mask&((1<<from)-1));let m=mask^(1<<from);s*=(-1)**pc(m&((1<<to)-1));return[m|(1<<to),s];}
function profile(tied){
 let G=P('2.2360679775'),omega=q(5),U=q(5),c=D(M(G,G),omega),Atot=S(c,D(U,q(2))),W=[q(2,5),q(1,5),q(2,5)],v=tied?W:[q(1,20),q(9,10),q(1,20)];
 ck(C(Atot,q(0))<0n,'actual signed repulsive');
 let delta=v.map(x=>M(Atot,x)),Ui=W.map((w,i)=>M(q(2),S(M(w,c),delta[i]))),mu=W.map((w,i)=>S(D(Ui[i],q(2)),M(q(2),M(w,c))));
 ck(eq(sum(Ui),U)&&eq(sum(W),q(1))&&eq(sum(mu),S(D(U,q(2)),M(q(2),c))),'profile totals');
 // Direct finite onsite PH coefficient identity (local completed-square affine reflection).
 for(let i=0;i<3;i++){let c0=M(W[i],c);
 let dn=sum([M(q(4),c0),N(Ui[i]),M(q(2),mu[i])]);let offset=sum([M(q(-4),c0),Ui[i],M(q(-2),mu[i])]);ck(eq(dn,q(0))&&eq(offset,q(0)),'PH coefficients');
 }
 return {W,Ui,mu,delta,G,omega,Atot};
}
function contraction(t){
 let k=t.k,base=1<<k,p=profile(t.tied),Mmax=t.M,phdim=(Mmax+1)**k;ck(Mmax===6&&t.g==='2.2360679775'&&t.U===5,'actual data');
 let basis=[];for(let up=0;up<base;up++)for(let dn=0;dn<base;dn++)if(pc(up)===t.u&&pc(dn)===t.d)basis.push(up|dn<<k);
 ck(t.Q.length===basis.length*phdim&&t.Q.every(s=>/^[1-9][0-9]*$/.test(s)),'basis/rational q');
 let ix=new Map(basis.map((m,i)=>[m,i])),v=t.Q.map(BigInt),shift=Array.from({length:k},(_,i)=>(Mmax+1)**i);
 let F=Array(Mmax+1).fill(1n);for(let i=1;i<=Mmax;i++)F[i]=F[i-1]*BigInt(i);let fact=F[Mmax]**BigInt(k);
 let ns=p.W.slice(0,k).map(w=>M(w,p.omega)),gs=p.W.slice(0,k).map(w=>M(w,p.G)),us=p.Ui.slice(0,k),cs=p.mu.slice(0,k);
 let lcm=(a,b)=>a/gcd(a,b)*b,scale=[q(1,2),...ns,...gs,...us,...cs].reduce((u,x)=>lcm(u,x[1]),1n),Z=x=>x[0]*(scale/x[1]);let ni=ns.map(Z),gi=gs.map(Z),ui=us.map(Z),ci=cs.map(Z),h=Z(q(1,2));
 let norm=0n,H=0n,diag=0n,hopping=0n,phonon=0n,hops=0,up=0,down=0;
 for(let e=0;e<basis.length;e++){
   let mask=basis[e],site=Array.from({length:k},(_,i)=>[(mask>>i)&1,(mask>>(i+k))&1]);
   // Generic signed spin-major CAR annihilation+creation, both orientations per edge; no adjacency shortcut.
   let transitions=[];
   for(let sigma=0;sigma<2;sigma++)for(let i=0;i<k-1;i++)for(let r=0;r<2;r++){
    let from=sigma*k+i+r,to=sigma*k+i+1-r,z=apply(mask,from,to);if(z){ck(ix.has(z[0])&&Math.abs(z[1])===1,'CAR sector');transitions.push([ix.get(z[0]),z[1]]);}
   }
   for(let b=0;b<phdim;b++){
    let m=shift.map(s=>Math.floor(b/s)%(Mmax+1)),den=m.reduce((a,z)=>a*F[z],1n);ck(fact%den===0n,'factorial');let wt=fact/den,a=v[e*phdim+b],w=wt*a*a;norm+=w;
    let diagonal=0n;for(let i=0;i<k;i++){let n=BigInt(site[i][0]+site[i][1]),D=BigInt(site[i][0]*site[i][1]);diagonal+=ni[i]*BigInt(m[i])+ui[i]*D-ci[i]*n;}
    diag+=diagonal*w;
    for(let [j,s]of transitions){hopping-=h*BigInt(s)*wt*a*v[j*phdim+b];hops++;}
    for(let i=0;i<k;i++){
      let n=BigInt(site[i][0]+site[i][1]);
      // oscillator parity sends +g to -g. Evaluate both directed edges, not doubling upward.
      if(m[i]<Mmax){phonon-=gi[i]*n*wt*a*v[e*phdim+b+shift[i]];up++;}
      if(m[i]>0){phonon-=gi[i]*n*BigInt(m[i])*wt*a*v[e*phdim+b-shift[i]];down++;}
    }
   }
 }
 H=diag+hopping+phonon;ck(norm>0n&&up===down,'trace census');
 return {k,tied:t.tied,u:t.u,d:t.d,E:str(q(H,scale*norm)),norm:String(norm),H:String(H),scale:String(scale),diag:String(diag),hopping:String(hopping),phonon:String(phonon),basis:basis.length,rows:basis.length*phdim,hops,up,down};
}
function cover(L,O,tied){
 let p=profile(tied),roles=Array.from({length:L},()=>[0,0,0]),bonds=Array(O?L-1:L).fill(0),counts=[0,0,0,0],coverList=[];
 // enumerate centers; include virtual centers -1 and L in O, not duplicate clipped dimers.
 for(let c=O?-1:0;c<(O?L+1:L);c++){
   let list=[];for(let j=-1;j<=1;j++){let x=O?c+j:(c+j+L)%L;if(x>=0&&x<L){roles[x][j+1]++;list.push(x);}}
   counts[list.length]++;coverList.push(list);
   for(let i=0;i+1<list.length;i++){let x=list[i],y=list[i+1];ck(y===(x+1)%L,'edge');bonds[x]++;}
 }
 ck(roles.every(r=>r.join(',')==='1,1,1')&&bonds.every(x=>x===2),'physical coverage');
 ck(counts.join(',')===(O?[0,2,2,L-2]:[0,0,0,L]).join(','),'literal census');
 // signed AP seam: each edge receives two copies of its physical sign, local open path gauge exact.
 let signed=bonds.map((n,i)=>n*(!O&&i===L-1?-1:1));ck(signed.every((n,i)=>n===(!O&&i===L-1?-2:2)),'AP signs');
 // Deliberate wrong four-dimer duplicate at both boundaries introduces extra one-unit incidence.
 if(O){let bad=bonds.slice();bad[0]++;bad[bad.length-1]++;ck(!bad.every(x=>x===2),'bad four-dimer control');}
 return {L,O,tied,counts,sites:roles.length,bonds:bonds.length,endpointSigns:[signed[0],signed.at(-1)],muTotal:str(sum(p.mu)),single:str(p.delta[0]),A:str(p.Atot)};
}
function replay(src,T,expected){
 let res=T.map(contraction),out=[];
 for(let x of res){let y=expected.res.find(r=>r.k===x.k&&r.tied===x.tied);for(let k of ['E','norm','H','scale'])ck(x[k]===y[k],'literal contraction '+k);}
 for(let tied of [true,false])for(let s of src.official.filter(x=>x.ref==='main')){
  let j=JSON.parse(s.raw),L=j.n_sites,O=j.boundary==='O',cc=cover(L,O,tied);
  ck(j.params.N_up===L/2&&j.params.N_dn===L/2&&j.params.g===2.2360679775&&j.params.t===1&&j.params.U===5&&j.params.w===5,'actual model');
  let e2=P(res.find(x=>x.tied===tied&&x.k===2).E),e3=P(res.find(x=>x.tied===tied&&x.k===3).E),mu=P(cc.muTotal),single=P(cc.single),site=D(sum([M(q(L),mu),M(q(cc.counts[3]),e3),M(q(cc.counts[2]),e2),M(q(cc.counts[1]),single)]),q(L));
  let old=P(src.prior.find(x=>x.startsWith(s.id+',')).split(',')[1]);
  let ref=expected.out.find(x=>x.tied===tied&&x.id===s.id);
  ck(eq(site,P(ref.site))&&cc.counts.join()===ref.counts.join()&&eq(old,P(ref.old))&&C(site,old)<0n,'correct ceiling');
  out.push({id:s.id,tied,site:str(site),old:str(old),margin:str(S(old,site)),cover:cc});
 }
 return {res,out};
}
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(replay(...(process.argv.slice(2).length?process.argv.slice(2):['source.json','trials.json','rows.json']).map(f=>JSON.parse(fs.readFileSync(f)))),null,2));}
