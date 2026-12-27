const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);
const sqrt=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x){if(!(x*x<=n&&(x+1n)*(x+1n)>n))throw Error('sqrt bracket');return x}x=y}};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const occupied=m=>Array.from({length:10},(_,a)=>a).filter(a=>m>>a&1);
const min=(x,y)=>x.cmp(y)<0?x:y;
const max=(x,y)=>x.cmp(y)>0?x:y;
function auditReserve(pair,old){
 let G=pair.G.map(q),D=pair.D.map(r=>r.map(q)),cat=pair.pairs.map(([a,b])=>+(a>=5)+ +(b>=5)),w=G.map((g,i)=>q(sqrt(q(10n**24n).div(g).fl())).mul([one,q('1/5'),q('1/40')][cat[i]])),s=G.map(()=>zero),erased=0,ix=[];for(let i=0;i<196;i++){if(!cat[i])ix.push(i);for(let j=i+1;j<196;j++){if(D[i][j].cmp(D[j][i]))throw Error("sym");if((!cat[i]&&!cat[j])||!D[i][j].a)continue;let a=D[i][j].abs().mul(w[j]).div(w[i]),b=D[i][j].abs().mul(w[i]).div(w[j]);if(a.cmp(0)<=0||b.cmp(0)<=0||a.mul(b).cmp(D[i][j].mul(D[i][j])))throw Error("erasure");s[i]=s[i].add(a);s[j]=s[j].add(b);erased++}}
 let diag=D.map((r,i)=>r[i].add(s[i])),H=ix.map(i=>ix.map(j=>i===j?diag[i]:D[i][j])),B=old.B.map(r=>r.map(q));if(ix.length!==25||erased!==2178)throw Error("pair census");for(let i=0;i<196;i++)if(w[i].str()!==old.weights[i]||s[i].str()!==old.shifts[i]||diag[i].str()!==old.diag[i])throw Error("pair donor");
 // Independent reverse Schur pivots on rational H, no reconstruction of author B.
 let Z=H.map(r=>r.slice()),piv=[];for(let k=24;k>=0;k--){let p=Z[k][k];if(p.cmp(0)<=0)throw Error("H not PD");piv.push(p.str());for(let i=0;i<k;i++)for(let j=0;j<=i;j++)Z[i][j]=Z[j][i]=Z[i][j].sub(Z[i][k].mul(Z[j][k]).div(p))}
 for(let i=0;i<25;i++)for(let j=0;j<25;j++){let x=zero;for(let k=0;k<25;k++)x=x.add(H[i][k].mul(B[k][j]));if(x.cmp(i===j?G[ix[i]]:zero))throw Error("inverse")}
 let Q1=Array(5).fill(null),Qv=[zero,null,null];for(let i=0;i<196;i++)if(cat[i]){let z=G[i].div(diag[i]);if(z.cmp(0)<=0)throw Error("reserve");Qv[cat[i]]=Qv[cat[i]]?min(Qv[cat[i]],z):z;if(cat[i]===1){let a=pair.pairs[i][0]<5?pair.pairs[i][0]:pair.pairs[i][1];Q1[a]=Q1[a]?min(Q1[a],z):z}}
 if(JSON.stringify(Q1.map(x=>x.str()))!==JSON.stringify(old.Q1)||JSON.stringify(Qv.map(x=>x.str()))!==JSON.stringify(old.Q))throw Error("reserve minima");
 return {B,erased,pivots:piv,checks:625,Q1,Q2:Qv[2],norm:old.norm.map(q)}
}
function auditBuild(b,nu,nd){
 let blocks=[],pair=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)pair.push([i,j]);let V=pair.map(([i,j])=>pair.map(([k,l])=>{let z=zero;if((i<5)===(k<5)&&(j<5)===(l<5))z=z.add(b.B[5*(i%5)+j%5][5*(k%5)+l%5]);if((i<5)===(l<5)&&(j<5)===(k<5))z=z.sub(b.B[5*(i%5)+j%5][5*(l%5)+k%5]);return z.mul(6)}));
 let act=(m,a,create)=>{let occupied=(m>>a)&1;if(occupied===+create)return null;return [m^(1<<a),pop(m&((1<<a)-1))&1?-1:1]};
 for(let u=0;u<=Math.min(nu,5);u++)for(let d=0;d<=Math.min(nd,5);d++){
 let masks=[];for(let m=0;m<1024;m++)if(pop(m&31)===u&&pop(m>>5)===d)masks.push(m);
 let idx=new Map(masks.map((x,i)=>[x,i])),H=masks.map(()=>masks.map(()=>zero)),G=masks.map(m=>occupied(m).reduce((s,i)=>s.mul(b.norm[i%5]),one));
 for(let c=0;c<masks.length;c++){let m=masks[c],o=occupied(m),ext=null,rr=nu+nd-u-d,core=o.reduce((s,i)=>s.add(b.Q1[i%5]),zero);
 for(let a=0;a<=Math.min(9,nu-u);a++)for(let e=0;e<=Math.min(9,nd-d);e++){let n=a+e;if(n>rr)continue;let z=q(-2*n).add(q(-9*(rr-n)).div(8)).add(core.mul(6*n)).add(b.Q2.mul(3*n*(n-1)));ext=ext===null?z:min(ext,z)}
 H[c][c]=ext.add(o.reduce((s,i)=>s.add(i%5===0?q(-18):q('-9/2')),zero));
 for(let k=0;k<pair.length;k++){let [a,b0]=pair[k],p=act(m,a,false);if(!p)continue;let r=act(p[0],b0,false);if(!r)continue;for(let l=0;l<pair.length;l++){if(!V[l][k].a)continue;let [i,j]=pair[l],x=act(r[0],j,true);if(!x)continue;let y=act(x[0],i,true);if(!y)continue;let row=idx.get(y[0]);if(row===undefined)throw Error("sector");H[row][c]=H[row][c].add(V[l][k].mul(p[1]*r[1]*x[1]*y[1]))}}
 }
 for(let i=0;i<H.length;i++)for(let j=0;j<i;j++)if(H[i][j].mul(G[i]).cmp(H[j][i].mul(G[j])))throw Error("metric symmetry");
 blocks.push({u,d,masks,H,G});
 }return blocks
}
function auditMatrix(b,lam,t,mode,upper=false){
 let {u,d,masks,H,G}=b,n=masks.length,di=H.map((r,i)=>{let c=+(!!(masks[i]&1))+(!!(masks[i]&32));return r[i].sub(q(lam).mul(mode==="empty"?+(c===0):mode==="deficiency"?2-c:+(c<2)))}),md=di.reduce(min),A=H.map((r,i)=>r.map((v,j)=>(i===j?di[i].sub(t):v).mul(G[i]))),K=A.map((r,i)=>r.map((v,j)=>v.mul(10n**13n).fl()+(i===j?BigInt(upper?n:-n):0n)));
 let last=1n,ps=[],neg=false,zeroPivot=false;for(let k=0;k<n;k++){let p=K[k][k];if(p<=0n){neg=p<0n;zeroPivot=p===0n;return{u,d,n,pass:false,negative:neg,zeroPivot,k,p:p.toString(),preceding:ps,minD:md.str()}}ps.push(p.toString().length);for(let i=k+1;i<n;i++)for(let j=k+1;j<=i;j++){let z=K[i][j]*p-K[i][k]*K[j][k];if(z%last)throw Error("nonexact division");K[i][j]=K[j][i]=z/last}last=p}
 return{u,d,n,pass:true,negative:false,pivots:ps.length,pivotDigits:ps,minD:md.str(),entries:n*(n+1)/2}
}
function independentC(pair,old){let b=auditReserve(pair,old),cs=[[3,3],[4,2],[5,1],[6,0]].map(([u,d])=>auditBuild(b,u,d)),positive=[['unpen','0','-202301/5000','absence'],['scaled-absence','45/4','-40733/1000','absence'],['scaled-empty','45/2','-404621/10000','empty'],['scaled-deficiency','45/4','-40733/1000','deficiency'],['fixed-absence-rescue','20','-9879/200','absence'],['fixed-empty-rescue','40','-1139/20','empty'],['fixed-deficiency-rescue','20','-56953/1000','deficiency']],neg=[['gate-unpen','0','-2023/50','absence'],['gate-scaled-absence','45/4','-2023/50','absence'],['gate-scaled-empty','45/2','-2023/50','empty'],['gate-scaled-deficiency','45/4','-2023/50','deficiency'],['fixed-absence-negative','20','-1012/25','absence'],['fixed-empty-negative','40','-1012/25','empty'],['fixed-deficiency-negative','20','-1012/25','deficiency']],out=[],nonwins=[];
 for(let [label,l,t,m]of positive){let r=cs.slice(0,2).map(c=>c.map(b=>auditMatrix(b,l,t,m)));if(r.flat().some(a=>!a.pass))throw Error("positive "+label);out.push({label,r});if(typeof notify==="function")notify({label,pivots:r.flat().reduce((s,a)=>s+a.pivots,0)})}
 for(let [label,l,t,m]of neg){let r=cs.slice(0,2).map(c=>{for(let b of c){let a=auditMatrix(b,l,t,m,true);if(a.negative)return a}throw Error("no neg "+label)});nonwins.push({label,r})}
 let spin=[{label:"S2",r:cs[2].map(b=>auditMatrix(b,'0','-200967/5000','absence'))},{label:"S3",r:cs[3].map(b=>auditMatrix(b,'0','-146041/5000','absence'))}];if(spin.flatMap(a=>a.r).some(a=>!a.pass))throw Error("spin");let negS2;for(let b of cs[2]){let a=auditMatrix(b,'0','-3747/100','absence',true);if(a.negative){negS2=a;break}}if(!negS2)throw Error("S2 neg");
 return{inverse:{erased:b.erased,checks:b.checks,pivots:b.pivots},positive:out,negative:nonwins,spin,negS2}
}
