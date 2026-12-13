from pathlib import Path
t=Path("terminal196.cpp").read_text()
u=t[:t.index('// usage:')]
u+=t[t.index('// usage:'):t.index(' if(argc==3)pre();')]
u=u.replace('argc==3||argc==6','argc==3||argc==4').replace('if(argc==6){','if(argc==4){').replace("anchor=atoi(argv[4]);dupl=atoi(argv[5]);","anchor=0;dupl=0;")
u+="""
  ifstream input(argv[2]); string l;
  map<Sig,Row> db;
  auto getRow = [&](auto&& self,Sig s)->const Row&{
    if(!s.size())return low;
    if(s.size()==1)return straight[s[0]];
    auto it=db.find(s);if(it!=db.end())return it->second;
    int v=s.back(); s.pop_back(); const Row& b=self(self,s);
    s.push_back(v);return db.emplace(s,joined(b,straight[v])).first->second;
  };
  int no=0,kept=0;
  while(getline(input,l)){
    istringstream h(l); Sig t; int x; while(h>>x)t.push_back(x);
    chk(t.size()>=3&&t.size()<=14&&t[0]>=0&&t[0]<=26&&accumulate(t.begin(),t.end(),0)==195,"sig");
    int n=t.size()-1;
    bool stop=t[0]+n>26;
    for(int j=1;j<=n;++j){
        chk(t[j]>=14&&t[j]<=98,"order");
        if(t[j]<=26&&t[j]+n-1>26)stop=true;
        if(cant[t[j]].empty())stop=true;
    }
    no++;
    if(stop)continue;
    Sig a(t.begin()+1,t.end()-2),b(t.end()-2,t.end());
    auto& A=getRow(getRow,a);
    auto& B=getRow(getRow,b);
    if(peel(A,accumulate(a.begin(),a.end(),0))||peel(B,b[0]+b[1]))continue;
    // The larger surplus must also reach every short branch.
    int extras=min(t[0],13);
    for(int s=0;s<N;s++)if(A[s]+B[M^s]<0 && min(A[s],B[M^s])< -extras){stop=true;break;}
    if(stop)continue;
    kept++;
    cout<<l<<'\\n';
  }
  cerr<<"cases "<<no<<" kept "<<kept<<" groups "<<db.size()<<endl;
}
"""
Path('pairs196.cpp').write_text(u)
