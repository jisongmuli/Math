"use strict";
// Integer-side checks for 05_03. No enumeration of trees is used in the proof.
let systems=0, pairs=0;
function ok(b, tag){ if(!b) throw Error(JSON.stringify(tag)); }
for(let n=12; n<=3000; n++) {
  const p=n+1-Math.floor((n-2)/10),q=Math.ceil(3*n/4)+2;
  ok(q<=p && q<=n,[n,p,q]);
  const S=(n+1)*(n+1-p)-1;
  for(let i=Math.ceil(n/6);i<=q;i++) ok(i*(p-i+1)>S,[n,p,i,S]);
  for(let i=3;i<=q;i++) ok((q-i+1)*(i-2)>=q-2,[n,q,i]);
  for(let T=3;T-1<n/6;T++) {
    const A=(q-T+2)*T+(T-2), f=Math.floor(T/2);
    ok(A>=n*(f+1)+2,[n,q,T,A,f]);pairs++;
  }
  for(let z=q;z<=n;z++) {
    ok(2*z>=n+2*(n-z),[n,z]);systems++;
  }
}
console.log("n=12..3000; q-systems="+systems+"; T-thresholds="+pairs+"; failures=0.");
