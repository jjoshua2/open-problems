function boundPPT(U,d,e,nu,max=200000){
 const S=10n**30n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),sqrt=n=>{if(n<0n)throw Error("sqrt");if(!n)return 0n;let y=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let z=(y+n/y)/2n;if(z>=y)return y*y===n?y:y+1n;y=z}},mlo=(a,b)=>F(a*b,S),mhi=(a,b)=>C(a*b,S),min=(a,b)=>a<b?a:b;
 let boxes=[[0n,d,0n,S,0]],count=0,skip=0,pass=0,deep=0,best=null;
 while(boxes.length){let [p0,p1,x0,x1,dep]=boxes.pop();count++;deep=Math.max(deep,dep);if(count>max)return{pass:false,limit:true,count,skip,deep};if(p0*(2n*S+x0)>2n*d*S){skip++;continue}p1=min(p1,C(2n*d*S,2n*S+x0));if(p1<p0){skip++;continue}
 let y=sqrt(C(3n*x1*(2n*S-x1),4n)),a0=U-12n*S+mlo(U/2n+2n*S,x0)-8n*y;
 let A=p1+nu,B=mhi(p1,S-x0)+nu,AB=A*B,den=S*S+S*(A+B)-AB;if(den<=0n||A>=S||B>=S)throw Error("PPT domain");let s=C(AB*S,den);if(s*9n>=2n*S)throw Error("monotonic domain");
 let l=mlo(a0>=0n?p0:p1,a0)+12n*s-8n*sqrt(2n*s*S);
 if(l>e){pass++;if(best===null||l<best)best=l;continue}
 if(dep>=36)return{pass:false,limit:false,count,skip,deep,l:String(l),at:[p0,p1,x0,x1].map(String)};
 // normalized width p/d vs x.
 if((p1-p0)*S>(x1-x0)*d){let m=(p0+p1)/2n;if(m===p0||m===p1)throw Error("split");boxes.push([p0,m,x0,x1,dep+1],[m,p1,x0,x1,dep+1])}else{let m=(x0+x1)/2n;if(m===x0||m===x1)throw Error("split");boxes.push([p0,p1,x0,m,dep+1],[p0,p1,m,x1,dep+1])}
 }
 return{pass:true,count,skip,passBoxes:pass,deep,minMargin:String(best-e),lower:String(best),scale:String(S)}
}

function replay(expected){
 const S=10n**30n,ceil=(n,d)=>n>=0n?(n+d-1n)/d:n/d, [U,L,delta]=[84n*S/5n,-390527n*S/250000n,83n*S/10n],old=-397412357082n*S/1000000000000n,now=-424401400727n*S/1000000000000n;
 function t0(e,nu){let d=ceil((e-L)*S,delta);if((d-1n)*delta>=(e-L)*S||d*delta<(e-L)*S)throw Error('outward density');return {U:String(U),e:String(e),d:String(d),nu:String(nu),result:boundPPT(U,d,e,nu,200000)}}
 const historic=t0(old,0n),row=expected.heldout.find(x=>x.anchor.id==='BoseHubbard/square_64_P_b64_U16.8'),record=row.certs[0];
 if(historic.d!==row.thermal[0].d||historic.e!==row.thermal[0].e||JSON.stringify({T:'0',...historic.result})!==JSON.stringify(record))throw Error('historic T0 exact replay');
 const matched=t0(old,S/1000n),newAnchor=t0(now,S/1000n);
 return {scale:String(S),rootCap:200000,depthCap:36,historic,matched,newAnchor,pass:newAnchor.result.pass&&!matched.result.pass}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),path=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{let b=fs.readFileSync(path.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');if(h!==sha)throw Error('hash '+sha);return JSON.parse(b)};
 let x=read('1a555848b949863ac476ccf5b51b4293af9efea0'),y=read('5157176f4ea2aa86872df97bed0848e10ca53a61');
 for(let [a,U]of [[x,16.8],[y,8.5]])if(a.model!=='BoseHubbard'||a.lattice!=='square'||a.n_sites!==64||a.boundary!=='P'||a.params.N_b!==64||a.params.t!==1||a.params.U!==U)throw Error('actual same geometry');
 let peer=read('c79a05dad4602b4a26d77cfb6bb861e980c03320'),up=read('c7ca6109e7b2027555d268e47b8cb4c53cc31204');
 if(peer.verdict!=='PASS'||peer.author!=='dddbbba6bc0b91dd12d144d6cf625b78c863a288'||up.verdict!=='PASS'||up.author!=='4de46b23c6dc9b4156faba9e169d2a54a4f644f8')throw Error('prior exact audit');
 let row=read('aa180a1d667b25b076d1831dd4500ff2119534e0').find(s=>s.id==='cap3-4'&&s.L===8);if(row.siteUpper12!=='-424401400727')throw Error('strong U');
 console.log(JSON.stringify(replay(read('e9ea3091d9a3753e1852b0cf27aea6e1564b76ba')),null,2));
}
