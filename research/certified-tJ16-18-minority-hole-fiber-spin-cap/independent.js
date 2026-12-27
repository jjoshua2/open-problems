const ck=(v,m)=>{if(!v)throw Error(m)},pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24};
function graph(N){let X=N===16?4:6,Y=N===16?4:3,v=[];for(let y=0;y<Y;y++)for(let x=0;x<X;x++)v.push([x,y]);let mod=x=>(x%6+6)%6,id=(x,y)=>N===16?x+':'+y:mod(x+y)+':'+mod(x-y),ids=new Map(v.map(([x,y],i)=>[id(x,y),i]));ck(ids.size===N,'vertices');let set=new Set;
 for(let [i,[x,y]]of v.entries())for(let [dx,dy]of [[1,0],[-1,0],[0,1],[0,-1]]){let j=ids.get(id(x+dx,y+dy));if(j!==undefined){ck(i!==j&&((v[i][0]+v[i][1]+v[j][0]+v[j][1])%2===1),'bipartite');set.add(Math.min(i,j)+':'+Math.max(i,j))}}
 let E=[...set].map(k=>k.split(':').map(Number));ck(E.length===(N===16?24:36),'edges');return{v,E}
}
function seam(seed){let {v,E}=graph(18),tile=i=>Math.floor(v[i][0]/3)*9+v[i][0]%3+3*v[i][1];E=E.map(([a,b])=>[tile(a),tile(b)]);let intra=E.filter(([a,b])=>Math.floor(a/9)===Math.floor(b/9)),cross=E.length-intra.length;ck(intra.length===24&&cross===12,'tile edges');
const F=2**18,mask=F-1,gauge=(u,d)=>{let p=0;for(let i=0;i<18;i++)if(d&(1<<i))p^=pc(u&(~((1<<(i+1))-1)))&1;return p?-1:1};
let holes=[],hindex=new Int32Array(F).fill(-1);for(let a=0;a<18;a++)for(let b=a+1;b<18;b++){let h=(1<<a)|(1<<b);hindex[h]=holes.length;holes.push({h,a,b,low:(1<<a)-1,mid:((1<<b)-1)^((1<<(a+1))-1),high:mask^((1<<(b+1))-1)})}
let rank=new Int32Array(65536).fill(-1),words=[];for(let x=0;x<65536;x++)if(pc(x)===8){rank[x]=words.length;words.push(x)}let n=words.length,dim=holes.length*n;ck(n===12870&&dim===1969110,'dimension');
function index(u,d){let h=hindex[mask^(u|d)];if(h<0)throw Error('hole rank');let {low,mid,high}=holes[h],z=(u&low)|((u&mid)>>>1)|((u&high)>>>2),k=rank[z];if(k<0)throw Error('up rank');return h*n+k}
let Uword=new Uint32Array(dim),Dword=new Uint32Array(dim);for(let h=0;h<holes.length;h++){let {a,b}=holes[h],low=(1<<a)-1,mid=((1<<(b-1))-1)^low,high=65535^((1<<(b-1))-1),o=mask^holes[h].h;for(let j=0;j<n;j++){let x=words[j],u=(x&low)|((x&mid)<<1)|((x&high)<<2),d=o^u,k=h*n+j;Uword[k]=u;Dword[k]=d;ck(index(u,d)===k,'rank inverse')}}
let B=[];for(let h=0;h<9;h++)for(let u=0;u<512;u++)if(!(u&(1<<h))&&pc(u)===4){let d=511^(1<<h)^u;B.push([u,d,gauge(u,d)])}
ck(B.length===630&&seed.length===630,'seed dim');let q=seed.map(x=>Math.floor((x+500000)/1000000));ck(q.every(x=>Number.isSafeInteger(x)&&Math.abs(x)<=1000),'seed bound');
let A=new Float64Array(dim),C=new Float64Array(dim),touched=new Uint8Array(dim),countA=0,maxA=0;
for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j++){let z=q[i]*q[j]*B[i][2]*B[j][2];if(!z)continue;let u=B[i][0]+512*B[j][0],d=B[i][1]+512*B[j][1],k=index(u,d);ck(!A[k],'product duplicate');A[k]=z;countA++;maxA=Math.max(maxA,Math.abs(z))}
let ed=E.map(([i,j])=>{let a=Math.min(i,j),b=Math.max(i,j),f=(1<<a)|(1<<b),bt=((1<<b)-1)^((1<<(a+1))-1);return[1<<a,1<<b,f,bt]});
function action(k,fn){let u=Uword[k],d=Dword[k],o=u|d,diag=0;for(let [a,b,f,bt]of ed){let oa=o&a,ob=o&b;if(Boolean(oa)!==Boolean(ob)){let occupied=oa?a:b,sign=pc(o&bt)%2?5:-5;if(u&occupied)fn(index(u^f,d),sign);else fn(index(u,d^f),sign)}else if(oa&&ob&&Boolean(u&a)!==Boolean(u&b)){diag--;fn(index(u^f,d^f),1)}}if(diag)fn(k,diag)}
let touchedN=0;for(let k=0;k<dim;k++)if(A[k]){let z=A[k];action(k,(l,w)=>{C[l]+=z*w;if(!touched[l]){touched[l]=1;touchedN++}})}
let D=0n,H=0n,H2=0n,H3=0n,maxC=0,maxHC=0;
for(let k=0;k<dim;k++){if(A[k]){D+=BigInt(A[k])**2n;H+=BigInt(A[k])*BigInt(C[k])}if(C[k]){let z=C[k];ck(Number.isSafeInteger(z),'C safe');maxC=Math.max(maxC,Math.abs(z));H2+=BigInt(z)**2n;let hz=0;action(k,(l,w)=>hz+=w*C[l]);ck(Number.isSafeInteger(hz),'HC safe');maxHC=Math.max(maxHC,Math.abs(hz));H3+=BigInt(z)*BigInt(hz)}}
function quotient(a){let t=BigInt(a),n=t*t*D-2n*t*H+H2,e=t*t*H-2n*t*H2+H3;ck(n>0n,'norm');return{a,n,e,d:5n*n}}
let best=quotient(-100);for(let a=-99;a<=100;a++){let q=quotient(a);if(q.e*best.d<best.e*q.d)best=q}
let control=quotient(0),str=x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,typeof v==='bigint'?String(v):v])),fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),T=10n**12n;
return{fullDim:dim,dim:[countA,touchedN],moments:[D,H,H2,H3].map(String),best:str(best),control:str(control),U12:String(ce(best.e*T,best.d)),product12:[String(fl(H*T,5n*D)),String(ce(H*T,5n*D))],control12:[String(fl(control.e*T,control.d)),String(ce(control.e*T,control.d))],maxA,maxC,maxHC,cross}
}
function interleavedCAR(){let {v,E}=graph(18),tile=i=>Math.floor(v[i][0]/3)*9+v[i][0]%3+3*v[i][1];E=E.map(([a,b])=>[tile(a),tile(b)]);let F=1<<18,pcB=x=>{let n=0;while(x){x&=x-1n;n++}return n},apply=(w,ops)=>{let sign=1;for(let [i,c]of ops){let b=1n<<BigInt(i),has=!!(w&b);if(has===c)return null;sign*=pcB(w&(b-1n))%2?-1:1;w^=b}return[w,sign]},checks=0;
for(let z=0;z<4096;z++){let a=z%18,b=(z*7+1)%18;if(a===b)b=(b+1)%18;let o=(F-1)^(1<<a)^(1<<b),u=0,d=0,w=0n;
 for(let i=0;i<18;i++)if(o&(1<<i)){if(((z*2654435761+i*1234567)>>>((i+z)%17))&1){u|=1<<i;w|=1n<<BigInt(2*i)}else{d|=1<<i;w|=1n<<BigInt(2*i+1)}}
 for(let [i,j]of E){let bt=((1<<Math.max(i,j))-1)^((1<<(Math.min(i,j)+1))-1);
 for(let s=0;s<2;s++)for(let [x,y]of [[i,j],[j,i]]){let m=s?d:u,act=apply(w,[[2*y+s,false],[2*x+s,true]]),legal=!!(m&(1<<y))&&!(o&(1<<x)),exp=legal?(pc(o&bt)%2?5:-5):0,got=act&&!(o&(1<<x))?-5*act[1]:0;ck(got===exp,'CAR hop');checks++}
 for(let [x,y]of [[i,j],[j,i]]){let act=apply(w,[[2*y,false],[2*y+1,true],[2*x+1,false],[2*x,true]]),legal=!!(d&(1<<x))&&!!(u&(1<<y));ck((act?act[1]:0)===(legal?1:0),'CAR exchange');checks++}
 }}return{checks}
}const S=1000000n,ceil=(n,d)=>(n+d-1n)/d;
function combinations(items,m){let out=[];function rec(start,k,z){if(k===0){out.push(z);return}for(let i=start;i<=items.length-k;i++)rec(i+1,k-1,z|(1<<items[i]))}rec(0,m,0);return out}
function geometry(N){let {v,E}=graph(N),h=combinations(Array.from({length:N},(_,i)=>i),2),map=new Map(h.map((z,i)=>[z,i])),edges=h.map(z=>E.filter(([a,b])=>Boolean(z&(1<<a))!==Boolean(z&(1<<b))).map(([a,b])=>map.get(z^(1<<a)^(1<<b))));for(let [i,row]of edges.entries()){ck(new Set(row).size===row.length,'duplicate hop');for(let j of row)ck(edges[j].includes(i),'hop symmetry')}return{v,E,h,edges}}
function spinRows(N,h,E,m){let occ=Array.from({length:N},(_,i)=>i).filter(i=>!(h&(1<<i))),z=combinations(occ,m),idx=new Map(z.map((x,i)=>[x,i])),pairs=E.filter(([i,j])=>!(h&(1<<i))&&!(h&(1<<j))),links=z.map(x=>pairs.filter(([i,j])=>Boolean(x&(1<<i))!==Boolean(x&(1<<j))).map(([i,j])=>idx.get(x^(1<<i)^(1<<j))));return{z,links}}
function propose(links){let q=Array(links.length).fill(1);for(let it=0;it<160;it++){let y=links.map((l,i)=>l.reduce((s,j)=>s+q[j],l.length*q[i])),z=Math.max(...y);if(!z)return Array(q.length).fill(1);q=y.map(x=>x/z)}return q.map(x=>Math.max(1,Math.round(x*1e10)))}
function capSpin(links,q){ck(q.length===links.length,'dimension');let w=q.map(x=>{ck(Number.isSafeInteger(x)&&x>0,'weight');return BigInt(x)}),cap=0n;for(let i=0;i<w.length;i++){let z=BigInt(links[i].length)*w[i];for(let j of links[i])z+=w[j];let c=ceil(S*z,w[i]);if(c>cap)cap=c}return cap}
function capHole(g,caps,q){ck(q.length===g.h.length,'hole dimension');let w=q.map(x=>{ck(Number.isSafeInteger(x)&&x>0,'hole weight');return BigInt(x)}),cap=0n;for(let i=0;i<w.length;i++){let z=caps[i]*w[i];for(let j of g.edges[i])z+=5n*S*w[j];let c=ceil(z,w[i]);if(c>cap)cap=c}return cap}
function replay(rows,selected16,selected18){let out=[],all={};for(let N of [16,18]){let g=geometry(N),selected=N===16?selected16:selected18,ref=rows[N+'_0'];ck(JSON.stringify(g.h)===JSON.stringify(ref.h),'hole order');let E=new Set(g.E.map(x=>x.join(',')));ck(ref.E.every(([i,j])=>E.has([Math.min(i,j),Math.max(i,j)].join(','))),'source graph');
for(let m=0;m<=(N===16?4:3);m++){
 let old=rows[N+'_'+m],caps=[],nr=0,exact=true;for(let i=0;i<g.h.length;i++){let a=spinRows(N,g.h[i],g.E,m),q=m===selected.m?selected.weights[i].q:propose(a.links),cap=capSpin(a.links,q);if(cap!==BigInt(old.caps[i].cap))exact=false;caps.push(cap);nr+=q.length;ck(a.z.length===old.caps[i].dim,'row count')}
 let c=capHole(g,caps,old.q),selectedQ=m===selected.m?capHole(g,caps,selected.q):null;if(selectedQ!==null)ck(selectedQ===c,'frozen hole q');out.push({N,m,rows:nr,cap:String(c),authorCap:old.cap,allLocalCapsMatch:exact});all[N+'_'+m]=caps
}
for(let m of [2,3]){let old=rows['add'+N+'_'+m],c=capHole(g,all[N+'_1'].map(x=>x*BigInt(m)),old.q);out.push({N,additive:m,cap:String(c),authorCap:old.cap})}
}return out}
if(typeof require!=='undefined'){const fs=require('fs'),path=require('path'),root=process.argv[2]||'.',mode=process.argv[3]||'all',read=n=>JSON.parse(fs.readFileSync(path.join(root,n),'utf8'));let r={};if(mode!=='seam')r.caps=replay(read('rows.json'),read('weights16.json'),read('weights18.json'));if(mode!=='caps'){r.seam=seam(read('seed.json'));r.car=interleavedCAR()}console.log(JSON.stringify(r,null,2))}