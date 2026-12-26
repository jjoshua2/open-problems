function energy(counts){
const Q=10n**18n,ceil=(a,b)=>(a+b-1n)/b;function atan(m){let lo=0n,hi=0n;for(let k=0n;k<32n;k++){let d=(2n*k+1n)*m**(2n*k+1n),a=Q/d,b=ceil(Q,d);if(k%2n){lo-=b;hi-=a}else{lo+=a;hi+=b}}hi+=ceil(Q,65n*m**65n);return [lo,hi];}
let [a,b]=atan(5n),[c,d]=atan(239n),piL=16n*a-4n*d,piU=16n*b-4n*c;
let x=0n,y=Q;while(y-x>1n){let m=(x+y)/2n;if(m**3n*2n*38n**2n*Q<9n*piU**4n)x=m;else y=m;}let ahi=y;let lo=0n,hi=Q;while(hi-lo>1n){let m=(lo+hi)/2n;if(m**3n*2n*38n**2n*Q<=9n*piL**4n)lo=m;else hi=m;}let alo=lo;
let out=[];for(let [inv,Lnom,Lprior,R,M] of [[1n,525930580000n,454734000000n,16,18],[2n,3209425880000n,3047716000000n,8,10]]){ 
for(let r=0;r<=16;r+=2){let c=counts.rows[r],kin=(60n+BigInt(r))*ahi*inv*inv, D=38n*Q,E=kin-9n*inv*D/10n,Eup=E*10n**12n/D; // positive numerator rounded UP below
Eup=ceil(E*10n**12n,D);
out.push({inv:String(inv),r,cumulative:c.cumulative,dmin:c.minD_signpaired,siteUp:String(Eup),belowActive:Eup<Lprior,belowVMC:Eup<Lnom});
}
}return {piL:String(piL),piU:String(piU),aLo:String(alo),aHi:String(ahi),rows:out};
}