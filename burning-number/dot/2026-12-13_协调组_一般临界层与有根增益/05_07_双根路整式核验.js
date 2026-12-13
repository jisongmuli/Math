// No certificate needed for 05_07. This is only an integer regression.
'use strict';
let par=0,branches=0;
for(let R=3;R<=180;R++)for(let s=Math.floor(R/2)+1;3*s<=2*R;s++){
 let g=R-s,G=2*g,p=2*s-R,w=2*Math.ceil(s/2)+1,j=(w-1)/2;
 for(let u=0;u<=Math.ceil(R/2);u++){
  let d=0;
  for(let k=Math.ceil(R/2)-u;k<Math.ceil(R/2);k++)d+=Math.min(g,R-2*k);
  if(d>=p)continue;
  let W=R+R%2-1-2*u;
  if(!(p<=g&&s<=G&&d>=2*u-R%2&&W>=G+1&&w<=W&&j<s))throw Error(JSON.stringify({R,s,g,p,w,j,u,d,W}));
  par++;
  for(let N=R+1;N<=2*s-d;N++){
   let l=2*s+1-d-N;
   // Extremal choices for e1,N2,F and n0.
   let n0min=1,n0max=2*s-d-G;
   if(!(l>=1&&l<=g&&G+1>=w&&n0min<=n0max&&w-n0max>=1&&w-n0min<=G))throw Error(JSON.stringify({R,s,u,d,N,l,n0max}));
   branches++;
  }
 }
}
let rec=0,low=0;
for(let R=1;R<=180;R++)for(let s=0;s<R;s++)for(let j=0;j<=s;j++){
 let g=R-s,G=2*g,w=Math.min(2*j+1,G+1),D=Math.min(2*R+1,2*G+w);
 if(D<=R+G+1)continue;
 if(!(D<=R+3*g+1&&D-2*G-1<=w-1&&G+1>=w&&w<=R))throw Error(JSON.stringify({R,s,j,g,w,D}));
 rec++;if(j===s)low++;
}
console.log(JSON.stringify({R:[3,180],par,branches,rec,jEqualsS:low},null,2));