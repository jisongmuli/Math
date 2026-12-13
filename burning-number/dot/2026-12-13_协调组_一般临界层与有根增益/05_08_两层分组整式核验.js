// 05_08: analytic envelope regression. Does not enumerate trees.
// R,S,delta,A: see note. Use largest possible missing-count u via delta>=4u-4.
'use strict';
const ok=(condition,tag,x)=>{if(!condition)throw Error(tag+' '+JSON.stringify(x));};
let params=0,cs1=0,cs2=0,cs3=0,largePair=0;
const evenAbove=z=>z+(z%2===0?2:1);
const oddAbove=z=>z+(z%2===0?1:2);
for(let R=3;R<=260;R++)for(let s=Math.floor(2*R/3)+1;7*s<=5*R-16;s++){
 const w=s+1+s%2,G=2*(R-s),p=2*s-R,T=w-G;
 for(let d=0;d<p;d++){
  const D=2*R+1-d;
  const W=R+R%2-1-2*Math.min(Math.floor((d+4)/4),Math.floor((d+R%2)/2));
  let rec={R,s,w,G,p,T,d,D,W};params++;
  ok(T>=2&&s+2*T<=R-12&&G>=4*T+24&&W>=w+4&&W>=2*p+1-d,'base',rec);
  let maxPair=2*p-1-d;
  for(let a=T;a<=maxPair;a++){
    const z=Math.max(w,oddAbove(a)),m=z-a;
    ok(z<=W && m>=1&&m<=G && 2*s-d<=2*R+1-m,'large pair',{...rec,a,z,m});
    largePair++;
  }
  for(let a=d;a<T;a++){
   const A=a-d;
   for(let c=d;c<T;c++){
    const C=c-d,m=Math.max(0,3*w+6-D-a-c);
    ok(m<=G&&Math.max(2*s+A,2*s+C,R+s-1+A+C)+m<=2*R,'3 helpers',{...rec,a,c,m});
    cs3++;
   }
   for(let b=T-1-a;b<=2*s-d;b++){
    const x=a+b,r=+(x===T-1);
    const B=2*R+1-w+x;
    if(x<=W-2){
      let z=Math.max(w,oddAbove(x)),m=z-x-r;
      ok(m>=1&&m<=G&&z<=W,'1 helper exists',{...rec,a,b,z,m});
      if(x>=w){
       ok(Math.max(2*s+A,b,R+A+b)+m<=2*R+1,'1 helper big',{...rec,a,b,m});
      }else if(b>=T-1-d){
       ok(Math.max(2*s+A,b,R+A+b)<=B,'1 helper middle',{...rec,a,b,m});
      }else{
       ok(D+a-w<=B&&b<=B,'1 helper small low',{...rec,a,b,m});
       let h0=w-1+A, h1q=2*s+2*A+b;
       ok(Math.max(2*s+A,b,h0+b)+r<=2*R && h0+m+r<=2*R &&
          h0+h1q+2*(m+r)<=4*R+1,'1 dynamic',{...rec,a,b,m,h0,h1q});
      }
      cs1++;
    }else{
      const z=Math.max(2*w+2,evenAbove(x)),u=z-w,m=z-x;
      ok(m>=1&&m<=G&&u<=W&&u>w,'2 helper exists',{...rec,a,b,m,z,u});
      let h1q=Math.max(R+s-1+2*A,b-u/2+2*s);
      let h0=R+A;
      ok(Math.max(2*s+A,b)<=2*R && h0+m<=2*R && 2*h0+u-3+2*m<=4*R+1 && h0+h1q+2*m<=4*R+1,
         '2 helper primary',{...rec,a,b,m,z,u,h0,h1q});
      if(b-u/2>R-A){
        const alt=2*R-s+1-A;
        ok(2*b-u-R+A<=alt && s-1+A<=alt && alt+m<=2*R && 2*alt+u-3+2*m<=4*R+1 && alt+h1q+2*m<=4*R+1,
           '2 helper alternate',{...rec,a,b,m,z,u,alt,h1q});
      }
      cs2++;
    }
   }
  }
 }
}
console.log(JSON.stringify({range:[3,260],params,largePair,cs1,cs2,cs3},null,2));