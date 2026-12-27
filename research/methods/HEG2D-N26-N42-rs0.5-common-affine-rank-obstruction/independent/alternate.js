
function independent(input,author){
 const Q=10n**45n,S=10n**12n,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 function rat(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero');let g=gcd(a,b);return[a/g,b/g]}
 const add=([a,b],[c,d])=>rat(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=([a,b],[c,d])=>rat(a*d,b*c),cmp=([a,b],[c,d])=>a*d-b*c;
 const floor=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ceil=(n,d)=>-floor(-n,d),up=([a,b])=>ceil(a*S,b),down=([a,b])=>floor(a*S,b),str=a=>a.join('/');
 function parse(x){x=String(x);if(x.includes('/'))return rat(...x.split('/'));if(x.includes('.')){let [a,b]=x.split('.');return rat(a+b,10n**BigInt(b.length))}return rat(x)}
 function arctan(m){let l=0n,u=0n;for(let j=0;j<100;j++){let d=BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1),a=Q/d,b=ceil(Q,d);if(j%2){l-=b;u-=a}else{l+=a;u+=b}}return[l,u+ceil(Q,201n*BigInt(m)**201n)]}
 let a=arctan(2),b=arctan(3),piL=rat(4n*(a[0]+b[0]),Q),piU=rat(4n*(a[1]+b[1]),Q);
 const choose=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
 function count(N,B){
 let n=N/2,occ=new Map;for(let x=-B;x<=B;x++)for(let y=-B;y<=B;y++){let k=x*x+y*y;if(k<=B)occ.set(k,(occ.get(k)||0)+1)}
 let p=Array.from({length:n+1},()=>Array(B+1).fill(0n));p[0][0]=1n;
 for(let [e,g]of [...occ].sort((a,b)=>a[0]-b[0])){let next=Array.from({length:n+1},()=>Array(B+1).fill(0n));let bins=Array.from({length:Math.min(n,g)+1},(_,j)=>choose(g,j));for(let i=0;i<=n;i++)for(let K=0;K<=B;K++)if(p[i][K])for(let j=0;j<bins.length&&j+i<=n&&K+j*e<=B;j++)next[i+j][K+j*e]+=p[i][K]*bins[j];p=next}
 let rows=[];for(let K=0;K<=B;K++){let c=0n;for(let h=0;h<=K;h++)c+=p[n][h]*p[n][K-h];if(c)rows.push({K,count:String(c),reflected:String(K%2?0n:p[n][K/2])})}
 return {rows,shells:[...occ].sort((a,b)=>a[0]-b[0]),single:p[n].map(String)};
 }
 function sqrt(x){if(x<=0n)throw Error('sqrt');let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}}
 let out=[],ext=[];
 for(let item of input){let N=item.N,ls=new Map(item.ls.map(x=>[x.r,parse(x.L)])),L=ls.get("0.5"),k=[mul(rat(8,N),piL),mul(rat(8,N),piU)],floors=[];
 for(let [r,z]of ls){let t=parse(r),coef=sub(rat(1),div(rat(1,2),t));let l=mul(coef,k[0]),h=mul(coef,k[1]);if(cmp(l,h)>0n)[l,h]=[h,l];floors.push({id:item.ls.find(x=>x.r===r).id,r,l,h,b:mul(mul(rat(2),t),z)})}
 floors.push({r:'potential',id:'pure charge',l:k[0],h:k[1],b:mul(rat(-2*N),parse('1.106103066708'))})
 let old=author.rank.find(x=>x.N===N),Rs=[];
 for(let [j,E]of [add(L,rat(N,200)),add(L,div(sub(parse(item.nominal),L),rat(10)))].entries()){
 let ar=old.rows[j];if(cmp(E,parse(ar.E)))throw Error('target');
 // scan integer kinetic K independently rather than division of affine coefficients.
 let ends=[];for(let d of floors)if(cmp(d.l,rat(0))>0n){let lo=-1,hi=-1;for(let K=0;K<=1000;K++){if(cmp(add(mul(d.h,rat(K)),d.b),E)<=0n)lo=K;if(cmp(add(mul(d.l,rat(K)),d.b),E)<=0n)hi=K}if(lo===1000||lo!==hi)throw Error('ambiguous');let x=ar.donors.find(x=>x.id===d.id);if(!x||x.B!==lo||x.Bsafe!==hi||cmp(parse(x.aUpper),d.h)<0n||cmp(parse(x.b),d.b))throw Error('donor mismatch');ends.push({id:d.id,B:lo})}
 let B=Math.min(...ends.map(x=>x.B)),dp=count(N,B);
 if(B!==ar.B||JSON.stringify(dp.rows)!==JSON.stringify(ar.countsByK))throw Error('DP mismatch');
 let dead=dp.rows.filter(x=>floors.every(d=>cmp(add(mul(d.h,rat(x.K)),d.b),E)<=0n)),sum=(r,k)=>r.reduce((v,x)=>v+BigInt(x[k]),0n).toString();
 if(JSON.stringify(dead.map(x=>x.K))!==JSON.stringify(ar.deadFromAllFloors)||sum(dead,'count')!==ar.deadCount||sum(dead,'reflected')!==ar.deadP0reflected||sum(dp.rows,'count')!==ar.count||sum(dp.rows,'reflected')!==ar.reflected)throw Error('rank mismatch');
 let d=floors.find(x=>x.r==='1'),cut=N===26?58:140,threshold=div(sub(E,mul(d.l,rat(cut+1))),rat(2)),extra=sub(threshold,ls.get('1'));
 if(cmp(threshold,parse(ar.requiredDonor1Strict))>0n||String(up(extra))!==ar.donor1ImprovementOutward)throw Error('threshold');
 let chords=[];for(let [r,z]of ls)if(cmp(parse(r),rat(1,2))>0n){let s=parse(r),left=rat(1,10),x=rat(1,2),Fa=mul(mul(left,left),ls.get('0.1')),Fs=mul(mul(s,s),z),val=div(add(mul(sub(s,x),Fa),mul(sub(x,left),Fs)),mul(sub(s,left),mul(x,x)));let t=ar.chords.find(t=>t.r===r);if(cmp(val,parse(t.lower))||String(down(val))!==t.outward||cmp(val,L)>0n)throw Error('chord');chords.push({r,val:str(val),floor:String(down(val))})}
 Rs.push({E:str(E),B,ends,dead:dead.map(x=>x.K),rank:sum(dead,'count'),P0:sum(dead,'reflected'),full:sum(dp.rows,'count'),allReflected:sum(dp.rows,'reflected'),dp,threshold:str(threshold),extra:String(up(extra)),chords,floors:floors.map(d=>({id:d.id,l:str(d.l),h:str(d.h),b:str(d.b)}))})
 }
 // explicit directed HF via ordered same-spin pair sum on spatial shell; ordered accounts two spins.
 let occ=[];for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)if(x*x+y*y<=(N===26?4:5))occ.push([x,y]);if(occ.length!==N/2)throw Error('HF shell');
 const K=occ.reduce((z,[x,y])=>z+2*(x*x+y*y),0),W=10n**30n,sc=sqrt(floor(piU[0]*BigInt(N)*W*W,piU[1]))+1n,vL=rat(2n*W,sc);
 let exchange=rat(0);for(let i=0;i<occ.length;i++)for(let j=0;j<occ.length;j++)if(i!==j){let [x,y]=occ[i],[u,v]=occ[j],d=BigInt((x-u)**2+(y-v)**2),r=sqrt(d*W*W)+1n;exchange=add(exchange,rat(W,r))}
 let U=sub(mul(rat(K),k[1]),mul(vL,add(exchange,mul(rat(N,2),parse('3.900264919'))))),oldHF=author.HF.find(x=>x.N===N);
 if(K!==oldHF.K||String(up(U))!==oldHF.HFupper||String(up(div(U,rat(N))))!==oldHF.HFupperPerE)throw Error('HF');
 out.push({N,L:str(L),rows:Rs,HF:{K,total:String(up(U)),perE:String(up(div(U,rat(N))))}})
 }
 return out;
}

const fs=require('fs'); console.log(JSON.stringify(independent(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2));
