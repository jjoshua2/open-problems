function exact(M,q,rs){
const D=10n**30n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>a>=0n?a/b:(a-b+1n)/b,gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
function atan(m){let lo=0n,hi=0n;for(let k=0n;k<48n;k++){let d=(2n*k+1n)*m**(2n*k+1n),a=floor(D,d),b=ceil(D,d);if(k%2n){lo-=b;hi-=a}else{lo+=a;hi+=b}}hi+=ceil(D,97n*m**97n);return [lo,hi];}
let [a,b]=atan(5n),[c,d]=atan(239n),piL=16n*a-4n*d,piU=16n*b-4n*c;
function root(p,den){let l=0n,h=10n*D;while(h-l>1n){let m=(l+h)/2n;if(m**3n*den<=p)l=m;else h=m;}return [l,h];}
let Llo=floor(root(4n*piL*14n*D*D,3n)[0]*BigInt(rs),10n),Lhi=ceil(root(4n*piU*14n*D*D,3n)[1]*BigInt(rs),10n);
let Q=q.map(BigInt),Z=0n,T=0n,V={};for(let i=0;i<Q.length;i++){Z+=BigInt(M.W[i])*Q[i]**2n;T+=BigInt(M.T[i])*Q[i]**2n;for(let j=0;j<Q.length;j++)for(let [m,v]of Object.entries(M.M[i][j]))V[m]=(V[m]||0n)+Q[i]*Q[j]*BigInt(v);}let P=0n,den=1n;for(let [m,v]of Object.entries(V)){let a=BigInt(m);P=P*a+v*den;den*=a;let g=gcd(P,den);P/=g;den/=g;}
let ktlo=floor(2n*piL*piL*T*D,14n*Z*Lhi*Lhi),kthi=ceil(2n*piU*piU*T*D,14n*Z*Llo*Llo);
let Vnum=P*D**3n,vl=floor(Vnum,14n*den*Z*(P>=0n?piU*Lhi:piL*Llo)),vh=ceil(Vnum,14n*den*Z*(P>=0n?piL*Llo:piU*Lhi));
let selflo=floor(-2837297480n*D*D,2n*10n**9n*Llo),selfhi=ceil(-2837297479n*D*D,2n*10n**9n*Lhi);
let lo=ktlo+vl+selflo,hi=kthi+vh+selfhi;return {Z:String(Z),T:String(T),V:Object.fromEntries(Object.entries(V).map(([m,v])=>[m,String(v)])),lo:String(floor(lo,10n**18n)),hi:String(ceil(hi,10n**18n)),Klo:String(ktlo),Khi:String(kthi),Vlo:String(vl+selflo),Vhi:String(vh+selfhi),pi:[String(piL),String(piU)],L:[String(Llo),String(Lhi)]};
}