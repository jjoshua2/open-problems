function response(anchor){
const F=10n**30n,D=10n**24n,T=10n**12n,N=18n,p=959921364904n*10n**18n,eps=F-p,fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;},up=n=>root(n)+(root(n)**2n===n?0n:1n),dot=(a,b)=>{let z=0n;for(let[k,v]of a)z+=v*(b.get(k)||0n);return z;};
let orb=[],ix=new Map;for(let s=0;s<2;s++)for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++){let k=[s,x,y].join(',');ix.set(k,orb.length);orb.push({s,x,y,k:x*x+y*y});}
let key=a=>a.join(','),base=orb.map((v,i)=>v.k<=2?i:-1).filter(i=>i>=0),HF=key(base),hf=new Map([[HF,1n]]);
function annih(a,i){let j=a.indexOf(i);if(j<0)return null;let b=a.slice();b.splice(j,1);return[b,j%2?-1n:1n];}
function create(a,i){if(a.includes(i))return null;let b=a.slice(),j=b.findIndex(x=>x>i);if(j<0)j=b.length;b.splice(j,0,i);return[b,j%2?-1n:1n];}
let actions=0;
function rho(v,q,spin){let a=new Map;for(let[k,z]of v){let w=k.split(',').map(Number);for(let i of w){let o=orb[i],j=ix.get([o.s,o.x+q[0],o.y+q[1]].join(','));if(j===undefined)throw Error('outside');let b=annih(w,i),c=create(b[0],j);if(!c)continue;let kk=key(c[0]),sg=spin&&o.s?-1n:1n;a.set(kk,(a.get(kk)||0n)+z*b[1]*c[1]*sg);actions++;}}for(let[k,z]of a)if(!z)a.delete(k);return a;}
const kap=anchor.kap.map(BigInt),self=anchor.self.map(BigInt),vL=BigInt(anchor.vl),vU=BigInt(anchor.vu),dist=(a,b)=>(orb[a].x-orb[b].x)**2+(orb[a].y-orb[b].y)**2;
function form(v){let Z=dot(v,v),K=0n,H=new Map,union=[...new Set([...v.keys()].flatMap(k=>k.split(',').map(Number)))],terms=0;for(let[k,z]of v){let w=k.split(',').map(Number);K+=z*z*w.reduce((s,i)=>s+BigInt(orb[i].k),0n);for(let c of w)for(let d of w){if(c===d)continue;let a=annih(w,c),b=annih(a[0],d),C=orb[c],D0=orb[d];for(let i of union){let I=orb[i];if(I.s!==C.s||i===c)continue;let j=ix.get([D0.s,C.x+D0.x-I.x,C.y+D0.y-I.y].join(','));if(j===undefined)continue;let x=create(b[0],j);if(!x)continue;let y=create(x[0],i);if(!y)continue;let target=v.get(key(y[0]));if(!target)continue;let r=dist(c,i);if(!r)throw Error('q0');H.set(r,(H.get(r)||0n)+z*target*a[1]*b[1]*x[1]*y[1]);terms++;}}}
for(let[k,z]of H){if(z%2n)throw Error('half');H.set(k,z/2n);}let lo=Z*self[0]+K*kap[0],hi=Z*self[1]+K*kap[1];for(let [d,z]of H){let l=root(BigInt(d)*F*F),u=l+(l*l===BigInt(d)*F*F?0n:1n),a=fd(vL*F,u),b=cd(vU*F,l);lo+=z*(z>=0n?a:b);hi+=z*(z>=0n?b:a);}
return {Z:String(Z),K:String(K),V:Object.fromEntries([...H].filter(([k,z])=>z).map(([k,z])=>[k,String(z)])),lo:String(lo),hi:String(hi),terms};}
let rows=[];
for(let spin of [false,true])for(let star of [[[1,0],[0,1]],[[1,1],[1,-1]]]){let phi=star.map(q=>rho(hf,q,spin)),w=phi.map((x,i)=>rho(x,star[i].map(z=>-z),spin)),mu=dot(phi[0],phi[0]),selfW=dot(w[0],w[0]),cross=dot(w[0],w[1]);if(mu!==dot(phi[1],phi[1])||selfW!==dot(w[1],w[1])||w.some(x=>x.get(HF)!==mu))throw Error('sym');let forms=phi.map(form);if(forms[0].lo!==forms[1].lo||forms[0].hi!==forms[1].hi)throw Error('form sym');
let den=BigInt(forms[0].hi)-721690000000000n*D/T*mu,ph=[];for(let h of base){let o=orb[h],q=star[0],j=ix.get([o.s,o.x+q[0],o.y+q[1]].join(','));if(base.includes(j))continue;ph.push(orb[j].k-o.k);}
let free=ph.reduce((s,d)=>s+cd(2n*D*F,N*BigInt(d)*kap[0]),0n),gap=star[0][1]===0?71952321451760n:47525689954458n,q2=BigInt(star[0][0]**2+star[0][1]**2),upper=cd(2n*q2*kap[1]*F*T*T,D*gap*gap);
function bounds(ortho2){let x=mu*root(p*F)-cd(up(ortho2*eps*F),2n);if(x<0n)x=0n;let chi=fd(2n*x*x*D,N*den*F),S=fd(x*x,N*mu*F),ratio=fd(chi*F,free);return {overlap:String(x),chi:String(chi),S:String(S),freeRatio:String(ratio)};}
let single=bounds(4n*(selfW-mu*mu)),average=bounds(2n*(selfW+cross-2n*mu*mu)),trace=(()=>{let x=mu*F-up(2n*selfW*eps*F);if(x<0n)x=0n;return String(fd(2n*x*x*D,N*den*F));})();
rows.push({spin,star,mu:String(mu),selfW:String(selfW),cross:String(cross),forms,den:String(den),free:String(free),upper:String(upper),single,average,trace,actions});}
return rows;
}
const fs=require('fs');const x=JSON.parse(fs.readFileSync(process.argv[2])).rows.find(x=>x.N===18);console.log(JSON.stringify(response(x),null,2));