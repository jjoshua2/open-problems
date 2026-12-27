
function independent(author,i){
 const D=10n**12n,k=25n*5230926716186n/BigInt(i*i),v=(5n*163860612785n+BigInt(i-1))/BigInt(i),C=(5n*25153374542077n+BigInt(i-1))/BigInt(i),self=-(5n*10224153465925n+BigInt(i-1))/BigInt(i),assert=(x,m)=>{if(!x)throw Error(m)},ceil=(a,b)=>{assert(a>=0n&&b>0n,"ceil");return (a+b-1n)/b};
 // Independent rational interval using alternating 40/41 terms, scaling 1e32.
 const scale=10n**32n,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,add=(a,b)=>{let n=a[0]*b[1]+b[0]*a[1],d=a[1]*b[1],g=gcd(n,d);return[n/g,d/g]},mult=(a,b)=>[a[0]*b,a[1]];
 function atan(n,m){let a=[0n,1n];for(let j=0;j<m;j++)a=add(a,[j%2?-1n:1n,BigInt(2*j+1)*n**BigInt(2*j+1)]);return a}
 let pa=add(mult(atan(5n,40),16n),mult(atan(239n,41),-4n)),pb=add(mult(atan(5n,41),16n),mult(atan(239n,40),-4n)),pl=pa[0]*scale/pa[1],pu=ceil(pb[0]*scale,pb[1]);
 function cub(n){let l=0n,r=scale*10n;while(r-l>1n){let m=(r+l)/2n;if(m**3n<=n)l=m;else r=m}return l}
 let ll=cub(56n*pl*scale*scale/3n),lu=cub(ceil(56n*pu*scale*scale,3n))+1n;
 assert(k*lu*lu*BigInt(i*i)<=200n*pl*pl*D,"k lower");assert(v*pl*ll*BigInt(i)>=10n*scale*scale*D,"v upper");assert(-self*ll*10n**9n*BigInt(i)>=70n*2837297480n*D*scale,"self lower");assert(C*10n**15n*BigInt(i)>=140n*898334805074170n*D,"V floor");
 const N=x=>x.reduce((s,y)=>s+y*y,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),plus=(a,b)=>a.map((x,i)=>x+b[i]),shape=a=>a.map(Math.abs).sort((a,b)=>b-a).join(","),pk=a=>a.join(",");
 let small=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z<=2)small.push([x,y,z]);
 // Independent enumeration of all one-spin seven-orbital Slaters with K<=7.
 let halves=[];function choose(i,out,K,mom){if(out.length===7){halves.push({out:out.slice(),K,mom});return}if(K>7)return;for(let j=i;j<=small.length-(7-out.length);j++){let x=small[j],kk=K+N(x);if(kk<=7)choose(j+1,[...out,x],kk,plus(mom,x))}}choose(0,[],0,[0,0,0]);
 let lower=halves.filter(x=>x.K===6),upper=halves.filter(x=>x.K===7);assert(lower.length===1&&upper.length===72&&halves.length===73,"one-spin shells");
 let sectors=new Map;for(const a of halves)for(const b of halves)if(a.K+b.K<=13){let m=plus(a.mom,b.mom),key=pk(m);if(!sectors.has(key))sectors.set(key,[]);sectors.get(key).push([a.out,b.out])}
 assert(sectors.size===39&&[...sectors.values()].reduce((s,x)=>s+x.length,0)===145,"P census");
 const reps=[["0,0,0","0,0,0"],["2,1,0","2,1,0"],["1,1,1","1,1,1"],["1,0,0","1,0,0"]],perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],canonical=a=>a.map(x=>x.map(pk).sort().join(";")).join("/");
 for(const [sh,key] of reps){let A=sectors.get(key),seen=new Set;assert(A,"rep");for(const p of perms)for(let f=0;f<8;f++){let tr=x=>p.map((j,i)=>x[j]*((f>>i)&1?-1:1)),id=pk(tr(key.split(",").map(Number))),B=sectors.get(id),set=new Set(B.map(canonical));assert(A.length===B.length&&A.every(a=>set.has(canonical(a.map(x=>x.map(tr))))),"orbit coverage");seen.add(id)}assert(seen.size===[...sectors.keys()].filter(x=>shape(x.split(",").map(Number))===sh).length,"orbit count")}
 const donor={5:46000000000000n,10:7105686000000n,20:-804006000000n},t=i===1?1496461000000000n:355333000000000n,select=i===1?[1496466000000000n,1496467000000000n]:[355400000000000n,355410000000000n],inputs=[...([5,10,20].map(d=>[t,d])),...select.map(E=>[E,20])],configs=inputs.map(([E,d])=>({E,a:k*BigInt(d-i)/BigInt(d),b:BigInt(d)*donor[d]/BigInt(i)})),targets=configs.map(r=>r.E);for(let j=0;j<configs.length;j++){const c=configs[j],r=[...author.controls,...author.selected][j];assert(c.E===BigInt(r.target)&&c.a===BigInt(r.qq)&&c.b===BigInt(r.bb)&&14n*c.a+c.b===BigInt(r.Qfloor)&&14n*c.a+c.b>c.E,'donor config');}let all=configs.map(()=>[]),signs=[];
 // Tail: exact integer shell count difference checked independently for every finite shell; analytic integral.
 function ta(K,R,E,a,b){let d=K===12?4n:6n,res=0n;for(let m=BigInt(R);m<=64n;m++){let N=(2n*m+1n)**3n-(2n*m-1n)**3n;assert(N===24n*m*m+2n,"shell");let den=a*(BigInt(K)+2n*m*m-d*m)+b-E;assert(den>0n,"tail");res+=ceil(91n*v*v*N,m**4n*den)}
 assert(2n*(a*(BigInt(K)+2n*65n**2n-d*65n)+b-E)>=a*65n**2n&&3n*65n>d,"integral guard");return res+ceil(91n*v*v*52n,3n*a*64n**3n)}
 for(const [sh,key] of reps){const raw=sectors.get(key),R=sh==="0,0,0"?5:4,K=R===5?12:13,B=2*R+1,size=B**3,orb=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++)orb.push({p:[x,y,z],s,n:x*x+y*y+z*z});
 const enc=(p,s)=>s*size+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R,states=raw.map(x=>x.flatMap((a,s)=>a.map(p=>enc(p,s))).sort((a,b)=>a-b)),pack=a=>String.fromCharCode(...a),Pmap=new Map(states.map((a,i)=>[pack(a),i])),dim=states.length;
 let diag=[],off=Array(dim).fill(0n),child=new Map,percol=Array(dim).fill(0),positive=0,negative=0,internal=0;
 for(let j=0;j<dim;j++){
 let A=states[j],occ=new Set(A),sumK=A.reduce((s,i)=>s+orb[i].n,0);assert(sumK===K,"K");let dd=k*BigInt(K)+self;
 for(let i=0;i<14;i++)for(let j2=i+1;j2<14;j2++)if(orb[A[i]].s===orb[A[j2]].s)dd-=ceil(v,BigInt(N(sub(orb[A[i]].p,orb[A[j2]].p))));diag.push(dd);
 // enumerate literal two-hole removal and transfer r, not output created u cube loop.
 for(let i=0;i<14;i++)for(let b=i+1;b<14;b++){let oi=A[i],oj=A[b],p=orb[oi],q=orb[oj],rest=A.filter((_,k)=>k!==i&&k!==b);
 for(let x=-R-p.p[0];x<=R-p.p[0];x++)for(let y=-R-p.p[1];y<=R-p.p[1];y++)for(let z=-R-p.p[2];z<=R-p.p[2];z++){
 let r=[x,y,z],u=plus(p.p,r),w=sub(q.p,r);if(w.some(t=>Math.abs(t)>R))continue;
 let ou=enc(u,p.s),ow=enc(w,q.s);if(ou>=ow||occ.has(ou)||occ.has(ow))continue;
 let d1=N(r),d2=N(sub(u,q.p));assert(d1>0&&(p.s!==q.s||d2>0),"pair denom");let num=p.s===q.s?d2-d1:1,den=p.s===q.s?d1*d2:d1;if(num===0)continue;
 // literal annihilate lower then higher; create ordered higher then lower.
 let sign=(i+b-1)%2?-1:1;let R2=rest.slice();for(let c of [ow,ou]){let at=R2.findIndex(a=>a>c);if(at<0)at=R2.length;if(at%2)sign=-sign;R2.splice(at,0,c)}
 if(sign*num>0)positive++;else negative++;
 let amp=ceil(v*BigInt(Math.abs(num)),BigInt(den)),ky=pack(R2),pidx=Pmap.get(ky);
 if(pidx!==undefined){assert(pidx!==j,"P diagonal");off[j]+=amp;internal++;continue}
 let ck=K-p.n-q.n+N(u)+N(w);assert(ck>=14&&R2.reduce((s,o)=>s+orb[o].n,0)===ck,"Q K");let t=child.get(ky);if(!t){t=[ck,0,[]];child.set(ky,t)}assert(t[0]===ck&&!t[2].some(([i])=>i===j),"duplicate");let nv=Number(amp);assert(BigInt(nv)===amp&&Number.isSafeInteger(t[1]+nv),"amp");t[1]+=nv;t[2].push([j,nv]);percol[j]++;
 }}
 }
 let grams=targets.map(E=>Array(dim).fill(0n));
 for(let [K2,total,vals] of child.values())for(let i=0;i<configs.length;i++){let den=configs[i].a*BigInt(K2)+configs[i].b-targets[i];assert(den>0n,"Q den");for(let [r,a] of vals)grams[i][r]+=ceil(BigInt(a)*BigInt(total),den)}
 signs.push({sh,positive,negative,internal,child:child.size});
 for(let i=0;i<configs.length;i++){let E=targets[i],tail=ta(K,R,E,configs[i].a,configs[i].b),corr=BigInt(dim)*tail,margins=diag.map((x,j)=>x-E-off[j]-grams[i][j]-corr);let out={shape:sh,sectorCount:[...sectors.keys()].filter(x=>shape(x.split(",").map(Number))===sh).length,dim,R,links:child.size,percol,diag:diag.map(String),off:off.map(String),finiteGramRow:grams[i].map(String),tailPerColumn:String(tail),tailTrace:String(corr),margins:margins.map(String),pass:margins.every(x=>x>0n)};
 const expected=([...author.controls,...author.selected][i]).rows.find(x=>x.shape===sh);assert(JSON.stringify(out)===JSON.stringify(expected),"row mismatch "+sh+" "+i);all[i].push(out)}
 }
 return {constants:{pi:[String(pl),String(pu)],L0:[String(ll),String(lu)],k:String(k),v:String(v),C:String(C),self:String(self)},census:{spinK6:lower.length,spinK7:upper.length,P:145,sectors:39},signs,all}
}


const fs=require('fs'),crypto=require('crypto');const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='43d76d9e569803d473fcae276d3203523f38053c')throw Error('author rows SHA');const r=JSON.parse(b);console.log(JSON.stringify([1,2].map(i=>independent({controls:r.controls.filter(x=>x.i===i).map(x=>x.row),selected:r.selected.filter(x=>x.i===i).map(x=>x.row)},i)),null,2));