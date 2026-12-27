
function verify(specs,donors){
const D=10n**12n,P=10n**36n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),pop=x=>x.toString(2).replace(/0/g,'').length,frac=s=>{let[n,d='1']=s.split('/');return[BigInt(n),BigInt(d)]},mul=(a,b)=>[fl(a[0]*b[0],P),ce(a[1]*b[1],P)];
function atan(n){let l=0n,h=0n;for(let k=0;k<60;k++){let den=BigInt(2*k+1)*n**BigInt(2*k+1),a=k%2?-P:P;l+=fl(a,den);h+=ce(a,den)}return[l,h+1n]}
const p=atan(5n),q=atan(239n),pi=[16n*p[0]-4n*q[1],16n*p[1]-4n*q[0]];
function cos(j){let x=[fl(pi[0]*BigInt(j),33n),ce(pi[1]*BigInt(j),33n)],x2=mul(x,x),term=[P,P],l=P,h=P;for(let k=1;k<=40;k++){let t=mul(term,x2),d=BigInt((2*k-1)*2*k);term=[fl(t[0],d),ce(t[1],d)];if(k%2){l-=term[1];h-=term[0]}else{l+=term[0];h+=term[1]}}let t=mul(term,x2),next=ce(t[1],81n*82n);return[l-next,h]}
const kinetic=Array(17).fill(0n);for(let m=0;m<=16;m++)for(let j=1;j<=16-m;j++)kinetic[m]+=fl(-4n*cos(j)[1]*D,P);
function op(x,f,t){if(!(x&(1<<f))||x&(1<<t))return null;let z=x^(1<<f),s=(pop(x&((1<<f)-1))+pop(z&((1<<t)-1)))%2?-1:1;return[z|(1<<t),s]}
function local(spec,family,un,ud){let k=family.k,all=[];for(let n=1;n<=k;n++){let rows=[];for(let t of family.local[n-1]){let ms=a=>Array.from({length:1<<n},(_,i)=>i).filter(i=>pop(i)===a),A=ms(t.a).flatMap(a=>ms(t.b).map(b=>a+(b<<n))),ix=new Map(A.map((m,i)=>[m,i])),q=t.q.map(BigInt);if(q.length!==A.length||q.some(x=>x<=0n))throw Error('witness');let lo=null,edges=0;for(let i=0;i<A.length;i++){let x=A[i],d=pop((x&((1<<n)-1))&(x>>n)),hop=0n;for(let sp=0;sp<2;sp++)for(let j=0;j<n-1;j++)for(let[f,g]of [[sp*n+j,sp*n+j+1],[sp*n+j+1,sp*n+j]]){let a=op(x,f,g);if(a){if(a[1]!==1||!ix.has(a[0]))throw Error('CAR');hop+=q[ix.get(a[0])];edges++}}let v=fl(D*(BigInt(k-1)*un*BigInt(d)*q[i]-BigInt(k)*ud*hop),BigInt(k)*ud*q[i]);if(lo===null||v<lo)lo=v}if(String(lo)!==t.floor)throw Error('floor mismatch');rows.push({a:t.a,b:t.b,N:A.length,edges,lo})}if(rows.length!==(n+1)**2)throw Error('sector count');all.push(rows)}return all}
function proof(spec){let g=BigInt(spec.g),gd=BigInt(spec.den),cn=g*g,cd=5n*gd*gd,un=2n*cn-cd,ud=cd,U=BigInt(spec.U),F=[];for(let family of spec.families){let a=local(spec,family,un,ud),k=family.k;let mu=BigInt(family.mu20);function dual(m,mu){let count=32-2*m,mins=a.map(rows=>rows.reduce((lo,t)=>{let x=t.lo-fl(0n,1n)-ce(D*BigInt(k-1)*mu*BigInt(t.a+t.b),BigInt(k)*20n);return lo===null||x<lo?x:lo},null));let total=BigInt(33-k)*mins[k-1]+2n*mins.slice(0,-1).reduce((a,b)=>a+b,0n);
return fl(total,BigInt(k-1))+fl(D*mu*BigInt(count),20n)-ce(D*(32n*cn+BigInt(16-m)*un),cd)}
let lows=Array.from({length:17},(_,m)=>dual(m,mu));let chosen=family.threshold;
if(lows[chosen]<=U||un*20n<=2n*mu*ud){if(!family.control)throw Error('fixed tangent fails')}if(!family.control&&lows.slice(chosen).some(x=>x<=U))throw Error('higher spin');let prior=lows[chosen-1];F.push({k,mu20:mu,threshold:chosen,control:family.control||false,local:a,fixed:lows,gap:lows[chosen]-U,prior})}
let pauli=kinetic.map((k,m)=>k-ce(D*(32n*cn+BigInt(16-m)*un),cd)),first=pauli.findIndex(x=>x>U);
let lw=[];for(let m=0;m<=16;m++){let best=null,name=null;for(let v of donors){let [a,b]=frac(v.u),[e,f]=frac(v.e);if(a*ud>un*b)continue;let num= -32n*cn*b*f-16n*un*b*f+32n*e*cd*b+(un*b-a*ud)*BigInt(m)*f,den=cd*b*f,z=fl(D*num,den);if(best===null||best<z){best=z;name=v.u}}lw.push({m,best,name})}
return{g:spec.g,den:spec.den,U,cn,cd,un,ud,pauli,pauliThreshold:first,lw,lwThreshold:lw.findIndex(x=>x.best>U),families:F}}
return JSON.parse(JSON.stringify({pi,kinetic,specs:specs.map(proof)},(_,x)=>typeof x==='bigint'?String(x):x));
}

function transfer(windows,specs){
const D=10n**12n,P=10n**36n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),mul=(a,b)=>[fl(a[0]*b[0],P),ce(a[1]*b[1],P)];
function atan(n){let l=0n,h=0n;for(let k=0;k<60;k++){let den=BigInt(2*k+1)*n**BigInt(2*k+1),a=k%2?-P:P;l+=fl(a,den);h+=ce(a,den)}return[l,h+1n]}
let p=atan(5n),q=atan(239n),pi=[16n*p[0]-4n*q[1],16n*p[1]-4n*q[0]];
function cos(j,N){let x=[fl(pi[0]*BigInt(j),BigInt(N)),ce(pi[1]*BigInt(j),BigInt(N))],x2=mul(x,x),term=[P,P],l=P,h=P;for(let k=1;k<=40;k++){let t=mul(term,x2),d=BigInt((2*k-1)*2*k);term=[fl(t[0],d),ce(t[1],d)];if(k%2){l-=term[1];h-=term[0]}else{l+=term[0];h+=term[1]}}let t=mul(term,x2),next=ce(t[1],81n*82n);return[l-next,h]}
let out=[];for(let x of specs){let N=x.N,k=x.k,mu=BigInt(x.mu20),g=BigInt(x.g),gd=BigInt(x.den),cn=g*g,cd=5n*gd*gd,un=2n*cn-cd,ud=cd,U=BigInt(x.U),w=windows.find(y=>y.g===x.g&&y.k===k);if(!w)throw Error('prior window');
let B=Array(N).fill(0),V=Array(N).fill(0),seam=0;for(let start=0;start<N;start++){let v=Array.from({length:k},(_,j)=>(start+j)%N),gauge=[1];if(new Set(v).size!==k)throw Error('window repeat');for(let i=0;i<k;i++){V[v[i]]++;if(i===k-1)continue;let j=v[i],a=j===N-1?-1:1;gauge.push(gauge[i]*a);if(gauge[i]*a*gauge[i+1]!==1)throw Error('gauge');B[j]++;if(a<0)seam++;if((v[i+1]-v[i])%2===0)throw Error('bipartite')}}
if(Array.from({length:N},(_,i)=>i===N-1?-1:1).reduce((a,b)=>a*b,1)!==-1||V.some(x=>x!==k)||B.some(x=>x!==k-1)||seam!==k-1)throw Error('window counts');
let min=w.local[k-1].reduce((z,t)=>{let a=BigInt(t.lo)-ce(D*BigInt(k-1)*mu*BigInt(t.a+t.b),BigInt(k)*20n);return z===null||a<z?a:z},null),loc=fl(BigInt(N)*min,BigInt(k-1));let kinetic=[0n];for(let p0=1;p0<=N/2;p0++){let j=2*Math.floor((p0-1)/2)+1;kinetic.push(kinetic[p0-1]+fl(-4n*cos(j,N)[1]*D,P))}
let rows=[];for(let m=0;m<=N/2;m++){let p=N/2-m,constant=ce(D*(BigInt(N)*cn+BigInt(p)*un),cd),pauli=kinetic[p]-constant,dual=loc+fl(D*mu*BigInt(2*p),20n)-constant;rows.push({m,p,pauli,dual,pauliGap:pauli-U,dualGap:dual-U})}
let i=rows.findIndex(t=>t.pauli>U),j=rows.findIndex(t=>t.dual>U);if(i<0||j<0||un*20n<=2n*mu*ud||rows.slice(j).some(t=>t.dual<=U))throw Error('threshold');let cap=null;
if(x.dLower){cap=Number(BigInt(N)/2n-ce(BigInt(N)*BigInt(x.dLower),D))}
let gain=rows[i].dual-rows[i].pauli;out.push({spec:x,min,loc,seam,pauliThreshold:i,dualThreshold:j,groundSpinCap:j-1,oldGroundSpinCap:cap,gainAtPauliThreshold:gain,pass:j<i||gain>=250000000000n,threshold:rows[j],predecessor:rows[j-1],pauliAtThreshold:rows[i],rows})}
return JSON.parse(JSON.stringify({pi,out},(_,x)=>typeof x==='bigint'?String(x):x));
}
const fs=require('fs'),prior=verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),specs=JSON.parse(fs.readFileSync(process.argv[4],'utf8')),windows=[{g:prior.specs[0].g,k:5,local:prior.specs[0].families[1].local},{g:prior.specs[1].g,k:4,local:prior.specs[1].families[0].local}],r=transfer(windows,specs);if(r.out.some(x=>!x.pass)||r.out.map(x=>x.dualThreshold).join(',')!=='7,5,96,64'||r.out.map(x=>x.pauliThreshold).join(',')!=='7,6,107,85')throw Error('heldout gate');console.log(JSON.stringify(r,null,2));