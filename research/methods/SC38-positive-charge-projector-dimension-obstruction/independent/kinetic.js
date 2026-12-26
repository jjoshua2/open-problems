function kinetic(counts,author){
let scale=10n**30n,ceil=(a,b)=> (a+b-1n)/b;
function atan(n){let L=0n,U=0n;for(let k=0n;k<100n;k++){let den=(2n*k+1n)*n**(2n*k+1n),lo=scale/den,hi=ceil(scale,den);if(k%2n){L-=hi;U-=lo}else{L+=lo;U+=hi}}U+=ceil(scale,201n*n**201n);return [L,U]}
let p=atan(2n),q=atan(3n),piL=4n*(p[0]+q[0]),piU=4n*(p[1]+q[1]);let aL=BigInt(author.aLo)*10n**12n,aU=BigInt(author.aHi)*10n**12n;
if(aL**3n*2n*38n**2n*scale>=9n*piL**4n||aU**3n*2n*38n**2n*scale<=9n*piU**4n)throw Error("cube");
let A=10n**18n,alo=BigInt(author.aLo),ahi=BigInt(author.aHi),D=38n*A,decimal=10n**12n;
let records=[];for(let row of author.rows){let inv=BigInt(row.inv),total=60n+BigInt(row.r),e=ceil((total*ahi*inv*inv-9n*inv*D/10n)*decimal,D),L=inv===1n?454734000000n:3047716000000n,U=inv===1n?525930580000n:3209425880000n;
if(String(e)!==row.siteUp||(e<L)!==row.belowActive||(e<U)!==row.belowVMC)throw Error("row");
records.push({inv:row.inv,r:row.r,e:String(e),active:row.belowActive,nominal:row.belowVMC})}
let extra=ceil((80n*ahi-9n*D/10n)*decimal,D);
let cond1=ceil((76n*ahi-454734n*D/1000000n)*decimal,D);
let cond2=ceil((68n*4n*ahi-3047716n*D/1000000n)*decimal,2n*D);
return {piL:String(piL),piU:String(piU),records,rank18rs1:String(extra),condCrs1:String(cond1),condCrs05:String(cond2)};
}