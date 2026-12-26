function require(x,m){if(!x)throw Error(m)}
function exactState(L,hnum,hden,steps=160,divisor=4200000){const V=L*L,N=1<<V;require(V<=16&&L>=3,'size');let edges=[];for(let i=0;i<L;i++)for(let j=0;j<L;j++){let a=i*L+j;edges.push([a,i*L+(j+1)%L],[a,((i+1)%L)*L+j])}
const z=new Int32Array(N);let v=new Float64Array(N).fill(1000000),w=new Float64Array(N);for(let m=0;m<N;m++)z[m]=edges.reduce((s,[a,b])=>s+(((m>>a^m>>b)&1)?-1:1),0);
let maxNum=0;for(let t=0;t<steps;t++){for(let m=0;m<N;m++){let x=hden*(2*V+z[m])*v[m];for(let i=0;i<V;i++)x+=hnum*v[m^(1<<i)];require(Number.isSafeInteger(x)&&x>=0,'sum');maxNum=Math.max(maxNum,x);let k=Math.floor(x/divisor);require(Number.isSafeInteger((k+1)*divisor)&&k*divisor<=x&&(k+1)*divisor>x,'divide');w[m]=k;}[v,w]=[w,v]}
let norm=0n,zz=0n,xx=0n;for(let m=0;m<N;m++){require(Number.isSafeInteger(v[m])&&v[m]>0,'weight');let p=BigInt(v[m]);norm+=p*p;zz+=BigInt(z[m])*p*p;for(let i=0;i<V;i++)xx+=p*BigInt(v[m^(1<<i)])}
function perm(m,f){let n=0;for(let i=0;i<L;i++)for(let j=0;j<L;j++)if(m>>(i*L+j)&1){let [x,y]=f(i,j);n|=1<<((x%L+L)%L*L+(y%L+L)%L)}return n;}
let gen=[(i,j)=>[i+1,j],(i,j)=>[i,j+1],(i,j)=>[-j,i],(i,j)=>[-i,j]];let checks=0;for(let m=0;m<N;m++)for(let f of gen){require(v[m]===v[perm(m,f)],'orbit');checks++}
let numer=-(BigInt(hden)*zz+BigInt(hnum)*xx),denom=BigInt(hden*V)*norm;return {L,V,steps,divisor,norm:String(norm),zz:String(zz),xx:String(xx),numer:String(numer),denom:String(denom),energy:Number(numer)/Number(denom),maxNum,checks,minweight:Math.min(...v),maxweight:Math.max(...v),v:Array.from(v)}}
// Exact affine-family moment witness schema (plain JS; no eigensolver or libraries).
// Integers/rational decimal strings only. A Pauli word is [[x,y,"X"|"Y"|"Z"],...].
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);require(d!==0n,'zero divisor');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
function readQ(x){require(typeof x==='string'&&/^-?\d+(\/\d+)?$/.test(x),'rational');let [n,d='1']=x.split('/');return Q(n,d)}
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),str=a=>a[1]===1n?String(a[0]):a.join('/');
const mod=(a,l)=>(a%l+l)%l;
function pt(a){require(Array.isArray(a)&&a.length===2&&a.every(x=>Number.isSafeInteger(x)&&Math.abs(x)<=1000000),'point');return a}
function wordCheck(w){require(Array.isArray(w),'word');let s=new Set;for(let a of w){require(Array.isArray(a)&&a.length===3&&['X','Y','Z'].includes(a[2]),'Pauli');pt(a.slice(0,2));let k=a.slice(0,2).join(',');require(!s.has(k),'duplicate word site');s.add(k)}}
function transform([x,y,p],g){if(g&4)x=-x;for(let i=0;i<(g&3);i++)[x,y]=[-y,x];return [x,y,p]}
function key(w,d4=true){wordCheck(w);if(!w.length)return 'I';let keys=[];for(let g=0;g<(d4?8:1);g++){
 let a=w.map(p=>transform(p,g));let x=Math.min(...a.map(p=>p[0])),y=Math.min(...a.map(p=>p[1]));
 let b=a.map(([i,j,p])=>[i-x,j-y,p]).sort((u,v)=>u[0]-v[0]||u[1]-v[1]||u[2].localeCompare(v[2]));keys.push(JSON.stringify(b));}
 return keys.sort()[0]}
function patchCheck(p,L){require(p&&Array.isArray(p.sites)&&p.sites.length>0&&Array.isArray(p.terms),'patch');let s=new Set,t=new Set;for(let a of p.sites){pt(a);let k=a.join(','),r=a.map(x=>mod(x,L)).join(',');require(!s.has(k)&&!t.has(r),'noninjective patch');s.add(k);t.add(r)}
 let w=readQ(p.weight);require(w[0]>=0n,'negative weight');for(let x of p.terms){wordCheck(x.word);for(let a of x.word)require(s.has(a.slice(0,2).join(',')),'word outside patch');require(typeof x.param==='string'&&/^(base|[A-Za-z][A-Za-z0-9_]{0,40})$/.test(x.param),'param');readQ(x.coeff)}}
function sig(patches,L,d4=true){require(Array.isArray(patches)&&patches.length>0,'patches');let mp=new Map;for(let p of patches){patchCheck(p,L);let weight=readQ(p.weight);for(let t of p.terms){let k=t.param+'|'+key(t.word,d4);let a=mul(weight,readQ(t.coeff));mp.set(k,add(mp.get(k)??Q(0),a))}}return new Map([...mp].filter(([k,x])=>x[0]!==0n))}
function equalMap(a,b){require(a.size===b.size,'signature count');for(let [k,x] of a){require(b.has(k)&&str(x)===str(b.get(k)),'signature mismatch '+k)}}
function checkCover(patches,L,h,d4=true){const target=[{weight:'1',sites:[[0,0],[1,0],[0,1]],terms:[
 {param:'base',word:[[0,0,'X']],coeff:str(Q(-h[0],h[1]))},
 {param:'base',word:[[0,0,'Z'],[1,0,'Z']],coeff:'-1'},
 {param:'base',word:[[0,0,'Z'],[0,1,'Z']],coeff:'-1'}]}];
 equalMap(sig(patches,L,d4),sig(target,L,d4));return true}
function expect(word,R){wordCheck(word);let L=R.L,N=R.v.length,v=R.v,sites=new Set,fl=0,sg=0,yy=0;for(let [x,y,p] of word){let i=mod(x,L)*L+mod(y,L);require(!sites.has(i),'word collision');sites.add(i);if(p==='X'||p==='Y')fl|=1<<i;if(p==='Y'||p==='Z')sg|=1<<i;if(p==='Y')yy++}
 let n=0n;for(let m=0;m<N;m++){let s=m&sg,par=0;while(s){s&=s-1;par^=1}let x=BigInt(v[m])*BigInt(v[m^fl]);n+=par?-x:x}
 if(yy%2){require(n===0n,'imaginary residue');return Q(0)}if(yy%4===2)n=-n;return Q(n,BigInt(R.norm))}
function expectParams(patches,R){let mp=new Map;for(let p of patches){patchCheck(p,R.L);for(let t of p.terms){let val=mul(mul(readQ(p.weight),readQ(t.coeff)),expect(t.word,R));mp.set(t.param,add(mp.get(t.param)??Q(0),val))}}return Object.fromEntries([...mp].map(([k,x])=>[k,str(x)]))}
function box(x0,y0,n,m){return Array.from({length:n*m},(_,i)=>[x0+Math.floor(i/m),y0+i%m])}
function selfTest(R){let h=Q(152219,50000),p=[{weight:'2/3',sites:box(0,0,4,4),terms:[]},{weight:'1/3',sites:box(-1,-1,4,4),terms:[]}],put=(a,param,word,coeff)=>p[a].terms.push({param,word,coeff});
 // Weighted orbit sum physical base. Directional allocation need not match individually when D4 averaged.
 put(0,'base',[[0,0,'Z'],[1,0,'Z']],'-3');put(1,'base',[[0,0,'X']],'-456657/50000');
 // Six independent split slopes: even/odd, offdiagonal, complex Pauli, constant.
 const B=[[[0,0,'X']],[[0,0,'Z'],[1,0,'Z']],[[0,0,'X'],[1,0,'Y'],[0,1,'Z']],[[0,0,'Y'],[1,1,'Y']],[[0,0,'X'],[0,1,'Z'],[1,0,'Y'],[1,1,'X']],[]];
 for(let [i,b] of B.entries()){let n='g'+i;put(0,n,b,'5/7');let d=b.map(x=>transform(x,1)).map(([x,y,q])=>[x+1,y,q]);put(1,n,d,'-10/7')}
 checkCover(p,R.L,h);let vals=expectParams(p,R);require(vals.base===str(Q(R.numer,R.denom)),'base expectation');for(let i=0;i<B.length;i++)require(vals['g'+i]==='0','slope');
 // Direct orbit tests with literal phases and signed products, no expectation from key alone.
 let tests=0;for(let b of B){let base=expect(b,R);for(let g=0;g<8;g++){let a=b.map(x=>transform(x,g)).map(([x,y,z])=>[x+3,y-2,z]);require(str(expect(a,R))===str(base),'orbit expectation');tests++}}
 const bad=(name,fn)=>{let rejected=false;try{fn()}catch(e){rejected=true}require(rejected,'missed '+name);return name};
 let controls=[],clone=()=>JSON.parse(JSON.stringify(p));
 controls.push(bad('noninjective L4 endpoint',()=>{let a=clone();a[0].sites.push([4,0]);checkCover(a,R.L,h)}));
 controls.push(bad('negative weight',()=>{let a=clone();a[0].weight='-2/3';checkCover(a,R.L,h)}));
 controls.push(bad('unclosed slope',()=>{let a=clone();a[1].terms.at(-1).coeff='-9/7';checkCover(a,R.L,h)}));
 controls.push(bad('wrong Pauli type',()=>{let a=clone();a[1].terms[2].word[0][2]='X';checkCover(a,R.L,h)}));
 controls.push(bad('omitted rotation under translation-only coverage',()=>checkCover(p,R.L,h,false)));
 controls.push(bad('wrong energy normalization',()=>{let a=clone();a[0].terms[0].coeff='-6';checkCover(a,R.L,h)}));
 controls.push(bad('duplicate local site',()=>{let a=clone();a[0].terms[0].word.push([0,0,'Z']);checkCover(a,R.L,h)}));
 controls.push(bad('word outside patch',()=>{let a=clone();a[0].terms[0].word[0][0]=10;checkCover(a,R.L,h)}));
 return {patches:p,expectations:vals,orbitChecks:tests,negativeControls:controls}
}

function replay(){
 const R=exactState(4,152219,50000),S=selfTest(R);
 let e=Q(R.numer,R.denom),L=Q(-390384628882103n,120000000000000n),gap=add(L,Q(-e[0],e[1]));
 require(gap[0]>0n,'no obstruction');
 require(e[0]*1000000n< -3254105n*e[1],'outward threshold');
 const {v,...result}=R;return {state:result,energyExact:str(e),comparatorExact:str(L),gapExact:str(gap),outwardCeiling:'-3.254105',schema:S}
}

console.log(JSON.stringify(replay(),null,2));
