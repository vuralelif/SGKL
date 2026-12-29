function SynStruct=Ysyn_generation_mismatch(W,N,numofsample,subdic)

M=length(N);

phi_syn=[0.161789185029959;0.296572233227646;0.612158631409779;0.889872613509539;0.246005358047098;0.294923799468857;0.259185171154562;0.264539506744223];
phi_syn(1:4)=phi_syn(1:4)/2;

for m=1:M
    [eigVectorS,eigValueS,Laplacian]=EigValandVec(W,N,m);
    V{m,1}=eigValueS;
    U{m,1}=eigVectorS;
    Lap{m,1}=Laplacian;
end

global mismatch
for m=1:M
    if(m==1)
        [Dsyn{m,1},vis_g_func1{m,1}]=Gfunction(phi_syn,1,m, U,V);
    else
        [Dsyn{m,1},vis_g_func1{m,1}]=Gfunction(phi_syn+mismatch*0.04*randn(8,1),1,m, U,V);
    end
    global GTSparsity
    Xsyn_ndist{m,1}=Generate_coefficients(numofsample(m),m,GTSparsity,N,subdic);
end


for m=1:M
    for i=1:numofsample(m)
        Ysyn_ndist{m,1}(:,i)= Dsyn{m,1}*Xsyn_ndist{m,1}(:,i)+0.05*randn(N(m),1); %Noise norm would be around 10% of signal norm
    end
end

SynStruct.vis_g_func1=vis_g_func1;
SynStruct.phi_syn=phi_syn;
SynStruct.Dsyn=Dsyn;
SynStruct.Xsyn_ndist=Xsyn_ndist;
SynStruct.Ysyn_ndist=Ysyn_ndist;

