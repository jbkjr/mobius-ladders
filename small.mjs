// Directed, nonnegative fixed-point bounds.  Every split retains both children.
import assert from 'node:assert/strict'
const B=1000000000000000n * (1n<<30n)
function floor(a,b){
  assert(a>=0n&&b>0n)
  return a/b
}
function ceil(a,b){return floor(a+b-1n,b)}
const lo=(...as)=>as.reduce((p,a)=>floor(p*a,B),B)
const hi=(...as)=>as.reduce((p,a)=>ceil(p*a,B),B)
const max=(a,b)=>a>=b?a:b
const t=26n*B/25n
const f=(e,E,u,U)=>{
  const a=lo(e,u), b=hi(E,U)
  const neg=hi(b,B-a,B+t-a,B+t-a,B+t-a,B+t-a)
  if(u===0n)return neg
  const h=max(hi(U,U),41n*B/40n-lo(5n*B/8n,u,u,u,u))
  const d=ceil(68n*E*h*B,125n*u*(B+a))
  const low=max(0n,B+a-d)
  return neg-lo(a,low,low,low,low,low)
}
let visits=0,ok=0,out=0,depth=0
const gamma=B/100n
function check(e,E,u,U,r,R,d){
  visits++
  depth=Math.max(depth,d)
  const v=lo(u,r),V=hi(U,R)
  const a=lo(u,u,u,u),b=lo(v,v,v,v)
  if(a+b>B){out++;return}
  const A=hi(U,U,U,U),C=hi(V,V,V,V)
  const s=5n*B+lo(10n*B,e,e,e,e)-gamma
  const g=s-f(e,E,u,U),j=s-f(e,E,v,V)
  const h=5n*B+ceil(4n*(B-r)*(B-r)*B*B,t*(B*B+r*r))
  const left=(B-C)*g+(B-A)*j
  const right=hi(5n*B,E,E,E,E,E,E,U,U,R,h,h,h,h,B-a,B-b)*B
  if(g>=0n && j>=0n && left>=right){ok++;return}
  assert(d<55)
  const x=15n*(E-e),y=2n*(U-u),z=2n*(R-r)
  if(x>=y&&x>=z){
     const m=(e+E)/2n
     assert(e<m && m<E)
     check(e,m,u,U,r,R,d+1);check(m,E,u,U,r,R,d+1)
  }else if(y>=z){
     const m=(u+U)/2n
     assert(u<m && m<U)
     check(e,E,u,m,r,R,d+1);check(e,E,m,U,r,R,d+1)
  }else{
     const m=(r+R)/2n
     assert(r<m && m<R)
     check(e,E,u,U,r,m,d+1);check(e,E,u,U,m,R,d+1)
  }
}
const endpoint=421n*B/1000n
assert(32n*endpoint**4n>B**4n)
check(0n,endpoint,0n,B,0n,B,0)
assert(visits===2*(ok+out)-1 && ok>0)
console.log('exact boxes',visits,'certified leaves',ok,'outside leaves',out,'max depth',depth)
console.log('coefficient 1/100 PASS')
