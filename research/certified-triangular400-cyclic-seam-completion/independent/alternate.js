function independent(qraw,old,ar,seamRaw) {
const N=1<<20,p=new Int32Array(N),states=[];let m=(1<<10)-1;while(m<N){states.push(m);let c=m&-m,r=m+c;m=(((r^m)>>>2)/c|0)|r}
if(states.length!==184756||qraw.length!==184756)throw Error("length");const dv=new DataView(qraw.buffer,qraw.byteOffset,qraw.byteLength);
for(let i=0;i<states.length/2;i++){let x=states[i],y=(N-1)^x;if(y!==states.at(-1-i))throw Error("inversion");p[x]=p[y]=dv.getInt16(2*i,true)}
const ed=[],local=[],seam=[],outer={1:0,8:0},steps=new Map([["1,0",8],["19,0",8],["0,1",8],["0,19",8],["1,19",8],["19,1",8],["1,1",1],["19,19",1],["2,19",1],["18,1",1],["1,18",1],["19,2",1]]);
const xyz=i=>[i%20,Math.floor(i/20)],site=(x,y)=>x+20*y,wt=(i,j)=>{let [x,y]=xyz(i),[X,Y]=xyz(j);return steps.get([(X-x+20)%20,(Y-y+20)%20].join(","))||0},loc=i=>{let [x,y]=xyz(i);return [x>>2,Math.floor(y/5),x%4+4*(y%5)]};
let groups=new Map,sg=new Map,collect=(M,k,z)=>{if(!M.has(k))M.set(k,[]);M.get(k).push(z)};for(let j=1;j<400;j++)for(let i=0;i<j;i++){let w=wt(i,j);if(!w)continue;ed.push([i,j,w]);if(wt((i+100)%400,(j+100)%400)!==w)throw Error("translation");let [s,t,u]=loc(i),[S,T,U]=loc(j);if(s!==S){outer[w]++;continue}if(t===T)collect(groups,s+","+t,[Math.min(u,U),Math.max(u,U),w]);else if((t+1)%4===T)collect(sg,s+","+t,[u,U,w]);else if((T+1)%4===t)collect(sg,s+","+T,[U,u,w]);else throw Error("alias")}
const canon=a=>a.map(x=>x.join(",")).sort().join(";"),l=groups.get("0,0"),se=sg.get("0,0");if(ed.length!==2400||groups.size!==20||sg.size!==20||[...groups.values()].some(x=>canon(x)!==canon(l))||[...sg.values()].some(x=>canon(x)!==canon(se)))throw Error("cover");
let G=0,E=0;for(let x of states)G+=p[x]**2;for(let [i,j,w]of l){let b=(1<<i)|(1<<j),val=0;for(let x of states){let a=p[x],di=((x>>i)^(x>>j))&1;val+=di?(-a*a+2*a*p[x^b]):a*a}E+=w*val}if(!Number.isSafeInteger(E)||E!==-16975596626918||G!==56067203402)throw Error("seed");
let cache=new Map;function dot(i,j,ax){let k=[Math.min(i,j),Math.max(i,j),ax].join(',');if(cache.has(k))return cache.get(k);let s=0,b=(1<<i)^(1<<j);for(let x of states){let a=p[x];s+=ax===2?a*a*(((x>>i)^(x>>j))&1?-1:1):a*p[x^b]}if(!Number.isSafeInteger(s))throw Error("dot");cache.set(k,BigInt(s));return BigInt(s)}
// Fixed Mz and complement-even kill mixed axes, YY=XX. Same-axis entries are evaluated directly; X flips both bits, ZZ diagonal.
let gnum=0n,cl=0n;for(let ax of [0,0,2]){for(let [i,j,w]of se)for(let [k,l,v]of se)gnum+=BigInt(w*v)*dot(i,k,ax)*dot(j,l,ax);let K=se.map(([i,j,w])=>se.map(([k,l,v])=>dot(j,k,ax)*BigInt(v)));let M=K.map(row=>row.map((_,j)=>row.reduce((z,x,k)=>z+x*K[k][j],0n)));for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++)cl+=M[i][j]*M[j][i]}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{let k=gcd(a,b);return [a/k,b/k]},parse=s=>{let[a,b="1"]=String(s).split("/");return Q(BigInt(a),BigInt(b))},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],S=a=>a.join('/');
let raw=JSON.parse(seamRaw.replace(/(-?\d{16,})(?=\s*[,\]])/g,'"$1"'))[0],gn=BigInt(G),en=BigInt(E);
if(BigInt(raw.G[0][0])!==gn*gn||BigInt(raw.G[1][1])!==gnum||BigInt(raw.H[0][0])!==2n*gn*en||BigInt(raw.H[0][1])!==gnum)throw Error("old pair raw");
let g=Q(gnum,gn*gn),e=Q(en,gn),h=Q(BigInt(raw.H[1][1]),gn*gn),c=Q(cl,gn**4n);
if(!eq(c,parse(old.closure)))throw Error("closure");
let Z=Q(0n),O=Q(1n),GG=Array.from({length:6},()=>Array.from({length:6},()=>Z)),HH=Array.from({length:6},()=>Array.from({length:6},()=>Z));
GG[0][0]=O;HH[0][0]=mul(Q(4n),e);GG[5][5]=mul(g,g);HH[5][5]=mul(Q(2n),mul(h,g));
for(let i=1;i<=4;i++){GG[i][i]=g;HH[i][i]=add(h,mul(Q(2n),mul(e,g)));HH[i][0]=HH[0][i]=g;HH[5][i]=HH[i][5]=i%2?mul(g,g):c}
let map=[0,1,2,3,5];for(let i=0;i<6;i++)for(let j=0;j<6;j++){if(!eq(GG[i][j],parse(ar.G[i][j]))||!eq(HH[i][j],parse(ar.H[i][j])))throw Error("new matrix");if(i!==4&&j!==4){if(!eq(GG[i][j],parse(old.G[map.indexOf(i)][map.indexOf(j)]))||!eq(HH[i][j],parse(old.H[map.indexOf(i)][map.indexOf(j)])))throw Error("old matrix")}}
let res={};for(let k of ["old","equalAllResponse","equalSingles","weighted"]){let r=ar[k],v=r.v.map(BigInt),form=M=>M.reduce((z,row,i)=>row.reduce((z,x,j)=>add(z,mul(x,Q(v[i]*v[j]))),z),Z),norm=form(GG),energy=form(HH),site=div(energy,mul(Q(2560n),norm));if(!eq(norm,parse(r.norm))||!eq(energy,parse(r.H))||!eq(site,parse(r.site)))throw Error(k);res[k]=S(site)}
// Reverse order Schur, exact positivity instead of same-order author pivots.
let low=Q(-481222443n,1000000000n),M=HH.map((row,i)=>row.map((x,j)=>add(x,neg(mul(mul(low,Q(2560n)),GG[i][j]))))),pivots=[];
for(let k=5;k>=0;k--){let pivot=M[k][k];if(pivot[0]<=0n)throw Error("PSD");pivots.push(S(pivot));for(let i=0;i<k;i++)for(let j=0;j<k;j++)M[i][j]=add(M[i][j],neg(div(mul(M[i][k],M[k][j]),pivot)))}
let val=parse(res.weighted),U=(val[0]*10n**12n/val[1]).toString(),rawU=(val[0]*1600n*10n**12n/val[1]).toString();return {G,E,outer,groups:groups.size,sg:sg.size,edges:ed.length,gnum:gnum.toString(),cl:S(c),allMatrices:true,rows:res,reversePivots:pivots,U,rawU,scalarSite:raw.site}
}