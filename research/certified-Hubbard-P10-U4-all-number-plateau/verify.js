const ck=(v,m)=>{if(!v)throw Error(m)},pc=x=>{let n=0;while(x){x&=x-1;n++}return n},bi=BigInt;
function graph(src){
 ck(src.instance_id==='Hubbard/chain_10_P_5_4'&&src.model==='Hubbard'&&src.n_sites===10&&src.boundary==='P'&&src.params.Nf===5&&src.params.U===4,'source');
 const sites=10,dim=44100,full=(1<<20)-1,cap=705600,A=Array.from({length:1024},(_,i)=>i).filter(x=>pc(x)===4),words=new Int32Array(dim),ix=new Int32Array(1<<20).fill(-1);
 let n=0;for(let b of A)for(let a of A){const w=a|(b<<10);words[n]=w;ix[w]=n;n++}ck(n===dim&&A.length===210,'complete N8 M0');
 const off=new Int32Array(dim+1),dst=new Int32Array(cap),sg=new Int8Array(cap),diag=new Int8Array(dim),phase=new Int8Array(dim);
 const hopping=(w,j,k)=>-((-1)**(pc(w&((1<<j)-1))+pc((w^(1<<j))&((1<<k)-1))));
 const phasePH=w=>{let f=full,p=1;for(let k=19;k>=0;k--)if(w>>k&1){if((pc(f&((1<<k)-1))+k%10)%2)p=-p;f^=1<<k}ck(f===(full^w),'PH complement');return p};
 for(let i=0;i<dim;i++){let w=words[i],x=full^w;phase[i]=phasePH(w);diag[i]=4*pc((w&1023)&(w>>10));ck(pc(x&1023)===6&&pc(x>>10)===6&&4*pc((x&1023)&(x>>10))===diag[i]+8,'PH diag shift')}
 let L=0,seam=0,plus=0,ph=0,signChecks=0;for(let i=0;i<dim;i++){off[i]=L;let w=words[i],x=full^w;for(let s=0;s<2;s++)for(let a=0;a<10;a++)for(let step of [-1,1]){let j=10*s+a,k=10*s+(a+step+10)%10;if(!(w>>j&1)||w>>k&1)continue;
 let z=w^(1<<j)^(1<<k),t=ix[z],h=hopping(w,j,k),lo=Math.min(j,k),hi=Math.max(j,k),bt=((1<<hi)-1)^((1<<(lo+1))-1);
 ck(h===-((-1)**pc(w&bt)),'CAR two ways');signChecks++;
 ck(t>=0&&L<cap,'targets/cap');ck((x^(1<<j)^(1<<k))===(full^words[t])&&h*phase[t]===hopping(x,k,j)*phase[i],'PH CAR');ph++;
 if(Math.abs(j-k)===9)seam++;if(h===1)plus++;dst[L]=t;sg[L]=h;L++}
 }off[dim]=L;
 let rev=0;for(let i=0;i<dim;i++)for(let k=off[i];k<off[i+1];k++){let j=dst[k],count=0;for(let t=off[j];t<off[j+1];t++)if(dst[t]===i&&sg[t]===sg[k])count++;ck(count===1,'reverse CAR');rev++}
 ck(L<=cap&&L*1200<=846720000,'fixed action cap');
 let conn=new Uint8Array(dim),stack=new Int32Array(dim),length=1;conn[0]=1;stack[0]=0;for(let a=0;a<length;a++){let i=stack[a];for(let k=off[i];k<off[i+1];k++){let j=dst[k];if(!conn[j]){conn[j]=1;stack[length++]=j}}}ck(length===dim,'signless graph connected');
 const info={dim,edges:L,seam,plus,ph,diagPH:dim,rev,signChecks,connected:length,phasePlus:Array.from(phase).filter(p=>p===1).length,edgeActionBudget:L*1200};
 return {words,off,dst,sg,diag,info}
}
function proposal(g){const n=g.info.dim,q=new Float64Array(n).fill(1),next=new Float64Array(n);
 // Literal fixed positive shifted power (50 I-H_abs), same source iteration as N9.
 for(let t=0;t<1200;t++){let max=0;for(let i=0;i<n;i++){let h=g.diag[i]*q[i];for(let k=g.off[i];k<g.off[i+1];k++)h-=q[g.dst[k]];let x=50*q[i]-h;ck(Number.isFinite(x)&&x>0,'positive proposal');next[i]=x;if(x>max)max=x}for(let i=0;i<n;i++)q[i]=next[i]/max}
 return Array.from(q,v=>Math.round(1e9*v))
}
function exact(g,q){
 const n=g.info.dim;ck(q.length===n&&q.every(x=>Number.isSafeInteger(x)&&x>0&&x<=1000000000),'integer positive q guard');
 let min=null,uniform=null,minWord=null,uniformWord=null,Z=0n,H=0n,Ha=0n,maxAbs=0,qMin=1000000000;
 for(let i=0;i<n;i++){let a=g.diag[i]*q[i],h=a,ha=a,degree=g.off[i+1]-g.off[i];
 ck((g.diag[i]+degree)*1000000000<2**53,'exact integer row guard');for(let k=g.off[i];k<g.off[i+1];k++){let v=q[g.dst[k]];h+=g.sg[k]*v;ha-=v}ck(Number.isSafeInteger(h)&&Number.isSafeInteger(ha),'integer row');maxAbs=Math.max(maxAbs,Math.abs(h),Math.abs(ha));qMin=Math.min(qMin,q[i]);let x=bi(q[i]),y=bi(ha);if(min===null||y*min[1]<min[0]*x){min=[y,x];minWord=g.words[i]}
 let u=g.diag[i]-degree;if(uniform===null||u<uniform){uniform=u;uniformWord=g.words[i]}Z+=x*x;H+=x*bi(h);Ha+=x*y
 }
 return {rowMinimum:min.map(String),minWord,uniformMinimum:String(uniform),uniformWord,qMin,qMax:Math.max(...q),Z:String(Z),H:String(H),Ha:String(Ha),maxAbs}
}

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=bi(a);b=bi(b);if(b<0n){a=-a;b=-b}ck(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},plus=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),minus=(a,b)=>plus(a,Q(-b[0],b[1])),times=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join('/'),parse=s=>Q(...s.split('/').map(bi)),max=(a,b)=>cmp(a,b)>0n?a:b,min=(a,b)=>cmp(a,b)<0n?a:b,S=10n**12n,floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),ticks=a=>[String(floor(a[0]*S,a[1])),String(ceil(a[0]*S,a[1]))];
function sqrt(n){let lo=0n,hi=1n;while(hi*hi<=n)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return[lo,hi]}
function scalar(cert,prior){
 // free spinful ten-site ring exact energies from primitive fifth roots:
 // 2 cos(pi/5)=phi=(1+sqrt5)/2, 2 cos(2pi/5)=psi=(sqrt5-1)/2.
 const B=10n**30n,[sl,su]=sqrt(5n*B*B);ck(sl*sl<=5n*B*B&&su*su>5n*B*B&&su-sl===1n,'directed radical');
 const levels=[{name:'-2',m:2,lower:Q(-2),upper:Q(-2)},{name:'-phi',m:4,lower:Q(-B-su,2n*B),upper:Q(-B-sl,2n*B)},{name:'-psi',m:4,lower:Q(B-su,2n*B),upper:Q(B-sl,2n*B)},{name:'+psi',m:4,lower:Q(sl-B,2n*B),upper:Q(su-B,2n*B)},{name:'+phi',m:4,lower:Q(B+sl,2n*B),upper:Q(B+su,2n*B)},{name:'+2',m:2,lower:Q(2),upper:Q(2)}];
 const free=[Q(0)];for(let r of levels)for(let i=0;i<r.m;i++)free.push(plus(free.at(-1),r.lower));ck(free.length===21&&levels.every((r,i)=>i===0||cmp(levels[i-1].upper,r.lower)<0),'spectrum complete ordering');
 const p9=prior.raw.rows.find(r=>r.kind==='abs'),e9=Q(...p9.L.map(bi)),E5=Q(-1859147086063226894079281255900n,318656886519106643432332492972n);
 ck(str(e9)==='-40312/5713'&&prior.raw.N===52920&&prior.raw.edges===576240,'prior N9');
 ck(cmp(E5,Q(bi(prior.scalar.neutral[0]),10n**15n))>=0n&&cmp(E5,Q(bi(prior.scalar.neutral[1]),10n**15n))<=0n,'neutral exact q bracket');
 let e8=Q(...cert.rowMinimum.map(bi)),mu=[Q(19,10),Q(21,10)],gate=Q(1,10),rows=[],minimum=null,matchedMin=null;
 for(let N=0;N<=20;N++){if(N===10)continue;let lowN=Math.min(N,20-N),base=free[lowN],old=lowN===9?max(base,e9):base,f=lowN===8?max(old,e8):old,shift=Q(N>10?4*(10-lowN):0);old=plus(old,shift);f=plus(f,shift);
 const ep=mu.map(m=>{let x=minus(minus(f,E5),times(m,Q(N-10))),y=minus(minus(old,E5),times(m,Q(N-10)));return {mu:str(m),gap:str(x),gapTicks:ticks(x),matchedGap:str(y),matchedGapTicks:ticks(y)}});
 const a=min(...ep.map(e=>parse(e.gap))),b=min(...ep.map(e=>parse(e.matchedGap)));minimum=minimum===null?a:min(minimum,a);matchedMin=matchedMin===null?b:min(matchedMin,b);
 rows.push({N,complementLowN:lowN,PHShift:str(shift),freeMatchedFloor:str(old),newFloor:str(f),endpoints:ep,minGap:str(a),minGapTicks:ticks(a),matchedMinGap:str(b),matchedMinGapTicks:ticks(b),pass:cmp(a,gate)>=0n,matchedPass:cmp(b,gate)>=0n})}
 return {radicalTicks30:[String(sl),String(su)],freeLevels:levels.map(r=>({name:r.name,multiplicity:r.m,lower:str(r.lower),upper:str(r.upper)})),freeFloors:free.map(str),neutralUpper:str(E5),inheritedE9Floor:str(e9),auxiliaryE8Floor:str(e8),auxiliaryE8Ticks:ticks(e8),auxiliaryGatePass:cmp(e8,Q(-19,2))>=0n,interval:mu.map(str),minimum:str(minimum),minimumTicks:ticks(minimum),matchedMinimum:str(matchedMin),matchedMinimumTicks:ticks(matchedMin),matchedNonwins:rows.filter(r=>!r.matchedPass).map(r=>r.N),allPass:rows.every(r=>r.pass),rows}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{const b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');ck(h===sha,'SHA '+sha);return b.toString('utf8')};
 const src=JSON.parse(read('d43c4917b733caa9803f026733c8a85cb911d4e2')),prior=JSON.parse(read('28a9709e2085fd776168c7349d0dd4a004d03bc4')),peer=JSON.parse(read('83c247218fa867e6751ba11d9ea8805493d6bfd0'));
 ck(peer.author==='7697e749d5479dc16ae0b3c5e5ddd946818ca232'&&peer.files['rows.json']==='28a9709e2085fd776168c7349d0dd4a004d03bc4','adjacent prior manifest');
 ck(read(peer.files['README.md']).includes('Independent FULL PASS'),'prior adjacent qualification');
 const neutral=read('8ed973d508ca891f31ffc8e436860be53db471e0');ck(neutral.includes('Independent FULL PASS')&&neutral.includes('318656886519106643432332492972')&&neutral.includes('1859147086063226894079281255900'),'neutral exact upper');
 const chunks=[{"start":0,"count":4000,"sha":"c06932fa5805d1a84ae09eb602db2f513359f65a"},{"start":4000,"count":4000,"sha":"6589c97f6a1c608c0bcc1d6ec12b78a143f315f7"},{"start":8000,"count":4000,"sha":"d5ca27885d3b5103891f0e1bbb668bc36310a9d4"},{"start":12000,"count":4000,"sha":"2be0faec9d5a94800f2f72cf70660b5955080fbf"},{"start":16000,"count":4000,"sha":"bf032d850dd921ad1c4bc803348f429672a4784f"},{"start":20000,"count":4000,"sha":"4b94d3bab48820012c30cf1eb3b4d853ed453ec0"},{"start":24000,"count":4000,"sha":"655349baabaa81e856751d4096fda25a91fd3ec4"},{"start":28000,"count":4000,"sha":"bfe9b31ea0df617cadb9aff540684ce5d416d348"},{"start":32000,"count":4000,"sha":"f60757ff13e403c0a289a7103a6e0dc831c87664"},{"start":36000,"count":4000,"sha":"9075af3916e3958d8403d4293cc21f7ce740f2ce"},{"start":40000,"count":4000,"sha":"8c774135ae38536987e08d59e46c4c04ee786dfb"},{"start":44000,"count":100,"sha":"3262d7c792997fb89ea96f8790f0a1a9b67c3be8"}],q=[];for(let c of chunks){ck(q.length===c.start,'chunk ordering');let a=JSON.parse(read(c.sha));ck(a.length===c.count,'chunk size');q.push(...a)}
 const g=graph(src),cert=exact(g,q);const out={graph:g.info,certificate:cert,scalar:scalar(cert,prior)};console.log(JSON.stringify(out,null,2));
}
