function planarM2States(R){
let W=2*R+1,V=W*W,enc=(x,y,s)=>s*V+(x+R)*W+y+R,xy=[],spin=[],K=[],modes=[];
for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){let id=enc(x,y,s);xy[id]=[x,y];spin[id]=s;K[id]=x*x+y*y;modes.push(id)}
const shell=(s,k)=>modes.filter(i=>spin[i]===s&&K[i]===k),base=(s,k)=>modes.filter(i=>spin[i]===s&&K[i]<=k),comb=(a,k)=>{let r=[];function dfs(i,x){if(x.length===k){r.push(x);return}for(let j=i;j<=a.length-(k-x.length);j++)dfs(j+1,[...x,a[j]])}dfs(0,[]);return r},srt=a=>a.sort((a,b)=>a-b);
let up=base(0,4),dn=base(1,2),up5=shell(0,5),dn4=shell(1,4),dn5=shell(1,5),up4=shell(0,4);
let u0=comb(up5,2).map(x=>srt([...up,...x])),u1=up4.flatMap(h=>comb(up5,3).map(x=>srt([...up.filter(v=>v!==h),...x]))),d0=comb(dn4,2).map(x=>srt([...dn,...x])),d1=dn4.flatMap(x=>dn5.map(y=>srt([...dn,x,y])));
let groups=new Map,add=(a,b,K0)=>{let st=srt([...a,...b]),m=st.reduce((m,v)=>[m[0]+xy[v][0],m[1]+xy[v][1]],[0,0]);if(st.reduce((s,v)=>s+K[v],0)!==K0||((m[0]+m[1]-K0)%2)!==0)throw Error("kin parity");let key=m.join();if(!groups.has(key))groups.set(key,[]);groups.get(key).push(st)};
for(let a of u0)for(let b of d0)add(a,b,58);
for(let a of u0)for(let b of d1)add(a,b,59);
for(let a of u1)for(let b of d0)add(a,b,59);
let reps=new Map;
for(let [key,st]of groups){let m=key.split(",").map(Number),shape=m.map(Math.abs).sort((a,b)=>b-a).join();if(!reps.has(shape))reps.set(shape,{key,dim:st.length,count:0,K0:st[0].reduce((s,v)=>s+K[v],0)});let r=reps.get(shape);r.count++;if(r.dim!==st.length)throw Error("orbit dim");}
return {R,W,V,enc,xy,spin,K,modes,groups,reps:[...reps.entries()].map(([shape,x])=>({shape,...x}))};
}
function planarM2Schur(R,E,keyFilter="even"){
 const setup=planarM2States(R),{enc,xy,spin,K,modes,groups,reps}=setup,S=10n**12n,P=10n**20n,ceil=(x,y)=>x/y+(x>0n&&x%y?1n:0n),floor=(x,y)=>x/y-(x<0n&&x%y?1n:0n),root=n=>{let l=0n,h=1n<<BigInt((n.toString(2).length+2)>>1);while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m}return l};
 const k=24166097335305n,vl=1106466806106n,vu=1106466806107n,self=-56101677711431n,a=19332877868244n,b=43388800000000n,den=K=>a*BigInt(K)+b-E;
 if(den(60)<=0n)throw Error("absent guard");const dist=(p,q)=>(xy[p][0]-xy[q][0])**2+(xy[p][1]-xy[q][1])**2,rad=new Map,amp=new Map;
 function radv(d){if(!rad.has(d)){if(d<=0)throw Error("d");let r=root(BigInt(d)*P*P);rad.set(d,[floor(vl*P,r+1n),ceil(vu*P,r)])}return rad.get(d)}
 function amplitude(p,q,c,sign){let d=dist(p,c),e=spin[p]===spin[q]?dist(q,c):0;if(d===e)return[0n,0n];let key=d*10000+e;if(!amp.has(key)){let [l,h]=radv(d);if(e){let [u,v]=radv(e);l-=v;h-=u}amp.set(key,[l,h])}let [l,h]=amp.get(key);return sign>0?[l,h]:[-h,-l]}
 function pairSign(A,i,j,c,d){let rem=A.filter((_,k)=>k!==i&&k!==j),sign=(i+j-1)%2?-1:1;for(let x of[d,c]){let at=rem.findIndex(v=>v>x);if(at<0)at=rem.length;if(at%2)sign=-sign;rem.splice(at,0,x)}return{rem,sign}}
 const tailcache=new Map;function tail(K0,c,d){let key=[K0,c,d].join();if(tailcache.has(key))return tailcache.get(key);let z=0n;for(let m=BigInt(R+1-c);m<=128n;m++){let dd=den(K0+Number(2n*m*m-BigInt(d)*m));if(dd<=0n||4n*m<BigInt(d))throw Error("tail");z+=ceil(8n*vu*vu,m*dd)}if(a*(BigInt(K0)+129n*129n-BigInt(d)*129n)+b-E<0n)throw Error("integral");z+=ceil(8n*vu*vu,2n*a*128n**2n);tailcache.set(key,z);return z}
 const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,pack=x=>String.fromCharCode(...x),res=[];
 for(let rep of reps.filter(x=>keyFilter==="all"||(keyFilter==="even"?x.K0===58:keyFilter==="odd"?x.K0===59:x.shape===keyFilter))){
  let st=groups.get(rep.key),K0=rep.K0,n=st.length,pmap=new Map(st.map((a,i)=>[pack(a),i])),seen=new Set,m=rep.key.split(",").map(Number);
  for(let p of [[0,1],[1,0]])for(let sign=0;sign<4;sign++){let f=x=>p.map((j,k)=>x[j]*(sign>>k&1?-1:1)),mom=f(m).join(),g=new Set(groups.get(mom).map(pack));if(st.length!==g.size)throw Error("D4");for(let A of st)if(!g.has(pack(A.map(i=>enc(...f(xy[i]),spin[i])).sort((a,b)=>a-b))))throw Error("D4 map");seen.add(mom)}if(seen.size!==rep.count)throw Error("D4 count");
  let kids=new Map,cores=new Map,diag=Array(n).fill(0n),hlo=Array.from({length:n},()=>Array(n).fill(0n)),hhi=Array.from({length:n},()=>Array(n).fill(0n)),zero=0,links=0,inner=0;
  for(let j=0;j<n;j++){let A=st[j],occ=new Set(A),dd=k*BigInt(K0)+self;
   for(let i=0;i<26;i++)for(let l=i+1;l<26;l++){let p=A[i],q=A[l],u=xy[p],v=xy[q],s=[u[0]+v[0],u[1]+v[1]],core=A.filter((_,k)=>k!==i&&k!==l),corekey=pack(core);
    if(s.some(x=>Math.abs(x)>R-2))throw Error("tail geometry");let c0=Math.max(...u.map(Math.abs),...v.map(Math.abs)),d0=Number(root(4n*BigInt(dist(p,q))));if(d0*d0<4*dist(p,q))d0++;let t=tail(K0,c0,d0),group=cores.get(corekey)||[];group.push([j,t]);cores.set(corekey,group);
    if(spin[p]===spin[q])dd-=radv(dist(p,q))[1];
    for(let x=Math.max(-R,s[0]-R);x<=Math.min(R,s[0]+R);x++)for(let y=Math.max(-R,s[1]-R);y<=Math.min(R,s[1]+R);y++){
      let c=enc(x,y,spin[p]),d=enc(s[0]-x,s[1]-y,spin[q]);if(c>=d||occ.has(c)||occ.has(d))continue;
      let {rem,sign}=pairSign(A,i,l,c,d),[lo,hi]=amplitude(p,q,c,sign);if(!lo&&!hi){zero++;continue}let id=pack(rem),l2=pmap.get(id);if(l2!==undefined){if(l2===j||hlo[j][l2]||hhi[j][l2])throw Error("dup P");hlo[j][l2]=lo;hhi[j][l2]=hi;inner++;continue}
      let kc=K0-K[p]-K[q]+K[c]+K[d];if(kc<K0+2||(kc-K0)%2)throw Error("Q parity");let child=kids.get(id);if(!child){child=[kc,[]];kids.set(id,child)}if(child[0]!==kc||child[1].some(v=>v[0]===j))throw Error("dup child");child[1].push([j,lo,hi]);links++;
    }
   }diag[j]=dd;
  }
  const tailRow=Array(n).fill(0n);for(let group of cores.values())for(let [j,t] of group)for(let [l,u] of group)tailRow[j]+=max(t,u);
  let glo=Array.from({length:n},()=>Array(n).fill(0n)),ghi=Array.from({length:n},()=>Array(n).fill(0n));
  for(let [K2,vals] of kids.values()){let d=den(K2);if(d<=0n)throw Error("Q den");for(let l=0;l<vals.length;l++)for(let h=l;h<vals.length;h++){let [i,a,b]=vals[l],[j,c,e]=vals[h],p=[a*c,a*e,b*c,b*e],lo=floor(p.reduce(min),d),hi=ceil(p.reduce(max),d);glo[i][j]+=lo;ghi[i][j]+=hi;if(i!==j){glo[j][i]+=lo;ghi[j][i]+=hi}}}
  let mat=Array.from({length:n},()=>Array(n).fill(0n)),rad=Array(n).fill(0n);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i===j)mat[i][i]=diag[i]-E-ghi[i][i]-tailRow[i];else{if(hlo[i][j]!==hlo[j][i]||hhi[i][j]!==hhi[j][i])throw Error("H hermitian");let lo=hlo[i][j]-ghi[i][j],hi=hhi[i][j]-glo[i][j],mid=floor(lo+hi,2n);mat[i][j]=mid;rad[i]+=max(mid-lo,hi-mid)}
  for(let i=0;i<n;i++)mat[i][i]-=rad[i];
  let gersh=mat.map((row,i)=>row[i]-row.reduce((s,x,j)=>s+(i===j?0n:x<0n?-x:x),0n)),M=mat.map(x=>x.slice()),last=1n,pivots=[],pass=true;
  // fraction-free LDL positive principals
  for(let i=0;i<n;i++){let p=M[i][i];pivots.push(p);if(p<=0n){pass=false;break;}for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++){let z=M[j][l]*p-M[j][i]*M[i][l];if(z%last!==0n)throw Error("Bareiss");M[j][l]=z/last;}last=p}
  res.push({shape:rep.shape,K0,dim:n,count:rep.count,R,children:kids.size,links,inner,zero,tailClasses:cores.size,diag:diag.map(String),tailRow:tailRow.map(String),mat:mat.map(x=>x.map(String)),gersh:gersh.map(String),pivots:pivots.map(String),pass})
 }
 return {R,E:String(E),k:String(k),a:String(a),b:String(b),vl:String(vl),vu:String(vu),self:String(self),Q60:String(den(60)),Q61:String(den(61)),keyFilter,reps:res}
}