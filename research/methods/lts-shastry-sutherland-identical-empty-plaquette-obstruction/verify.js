function verify(){
const N=128n,rows=[];
for(const [g,G] of [[6793n,1140n],[7000n,999n],[7050n,899n]]){
let min=null,mins=null,fail=0;for(let i=0n;i<N;i++)for(let j=0n;j<N;j++){
let lam=(2n*g-10000n)*(j+1n)+2500n*(N-j-1n),bb=3n*(2n*g-10000n)*j/2n+15000n*(N-j);
let a=4n*lam*(i+1n)*(N-i),b=bb*(i+1n)**2n,m=3n*G*N**3n+3n*g*i*N**2n-a-b,z=m*m-4n*a*b;if(m<0n||z<0n)fail++;if(min===null||z<min){min=z;mins=[String(i),String(j)]}}
rows.push({g:String(g)+'/10000',cells:String(N*N),reserve:String(G)+'/10000',floor:fail?null:String(-2n*g-G)+'/40000',minSquaredMargin:String(min),minCell:mins,fail});
}
if(rows[0].fail||rows[1].fail||!rows[2].fail)throw Error('control');
return rows
}