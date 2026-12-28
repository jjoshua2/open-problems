function kappa(){
let S=10n**60n,T=10n**12n,ce=(a,b)=>(a+b-1n)/b;function atan(n){let lo=0n,hi=0n;for(let k=0n;k<110n;k++){let d=(2n*k+1n)*n**(2n*k+1n),a=S/d,b=ce(S,d);if(k%2n){lo-=b;hi-=a}else{lo+=a;hi+=b}}hi+=ce(S,221n*n**221n);return[lo,hi]}
let a=atan(5n),b=atan(239n),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]];
function root(n){let a=0n,b=10n*S;while(b-a>1n){let m=(a+b)/2n;if(m*m*m<=n)a=m;else b=m}return a}
let ll=root(56n*pi[0]*S*S/3n),lu=root(ce(56n*pi[1]*S*S,3n))+1n;
// kappa(.1)=200 pi²/L0²
let lo=200n*pi[0]**2n*T/lu**2n,hi=ce(200n*pi[1]**2n*T,ll**2n);if(lo<130773167904650n||hi>130773167904674n)throw Error("kappa");return{pi:pi.map(String),L0:[ll,lu].map(String),kap:[lo,hi].map(String)}
}