clear all
clc

rng("shuffle");

addpath 'functions/'
rng default
dbstop if error


global GTSparsity
global mismatch
global kernelNumber


numTrials=5; % Number of Monte Carlo runs
kNNnumber=10; % k-NN graph construction
mismatch=0; % Whether the signal generation parameters are different for different graphs

N=30; % Number of nodes per graph
Mval=2; % Number of graphs
numofSample=[20 40]; % Number of signals for each graph

missRatio_vect=20:10:50; % Missing signal ratios to test




%%% Generate graphs

locs=4*(rand(N,2)-0.5);

%% Noise Added Point Locations #Same Noise pdf <-> Different Realizations
sigma=0.6;

W=cell(Mval,1);
U=cell(Mval,1);
V=cell(Mval,1);
L=cell(Mval,1);

for m=1:Mval
    locs_m = [locs(:,1)+sigma*randn(N,1) , locs(:,2)+sigma*randn(N,1) ];
    [W_m,D_m,L_m,U_m,V_m]=formKNNGraph(locs_m,kNNnumber);
    W{m}=W_m;
    U{m}=U_m;
    V{m}=diag(V_m);
    L{m}=L_m;
end

GTSparsity = round(0.5*N);

Ns=N*ones(Mval,1);

%%%% Form graph signals on the global graph and missing instances for
%%%% all trials
subDic=4;
kernelNumber=subDic;
SynStruct=Ysyn_generation_mismatch(W,Ns,numofSample,subDic);



for missRatio= missRatio_vect

    saveFolder=['./Outputs/' num2str(missRatio) '/'];
    if ~exist(saveFolder, 'dir')
        mkdir(saveFolder);
    end

    clear Ysyn_known Ysyn_unknown known_nodes unknown_nodes Select
    for ii=1:numTrials
        [Ysyn_knownHolder,Ysyn_unknownHolder,known_nodesHolder,unknown_nodesHolder,SelectHolder]=missing_data_S(missRatio,SynStruct.Ysyn_ndist,numofSample,Ns);
        Ysyn_known{ii}=Ysyn_knownHolder;
        Ysyn_unknown{ii}=Ysyn_unknownHolder;
        known_nodes{ii}=known_nodesHolder;
        unknown_nodes{ii}=unknown_nodesHolder;
        Select{ii}=SelectHolder;
    end

    %%% Form signal graphs
    sigma_tilda=200;
    W_tilda=cell(size(Ns,2),1);
    D_tilda=cell(size(Ns,2),1);
    L_tilda=cell(size(Ns,2),1);
    kNN_K=min([30 ceil(commonK/2)]);


    for repet=1:numTrials
        for m=1:size(Ns,1)
            W_tilda{m,repet}=zeros(size(SynStruct.Ysyn_ndist{m},2),size(SynStruct.Ysyn_ndist{m},2));
            for iter=1:size(SynStruct.Ysyn_ndist{m},2)
                for kM=1:size(SynStruct.Ysyn_ndist{m},2)

                    intersected=intersect(known_nodes{repet}{m,iter},known_nodes{repet}{m,kM});
                    setHolder=SynStruct.Ysyn_ndist{m}(intersected,iter);

                    diffHolder=SynStruct.Ysyn_ndist{m}(intersected,kM)-setHolder;

                    distHolder(1,kM)=exp(-( vecnorm(diffHolder).^2 ) / sigma_tilda);

                end
                [orderedDistances(:,iter), indexes(:,iter)]=sort(distHolder,'descend');

                W_tilda{m,repet}(iter,indexes(2:kNN_K+1,iter))=distHolder(indexes(2:kNN_K+1,iter))';

            end
            clear orderedDistances
            clear indexes distHolder
            W_tilda{m,repet}=sparse(W_tilda{m,repet}/2+transpose(W_tilda{m,repet})/2);

            D_tilda{m,repet}=sparse(diag(sum(W_tilda{m,repet},2)));
            L_tilda{m,repet}=sparse(eye(size(D_tilda{m,repet},1))-inv(sqrtm(D_tilda{m,repet}))*W_tilda{m,repet}*inv(sqrtm(D_tilda{m,repet})));
        end
    end


    %%% Run SGKL algorithm
    [MSE_known, MSE_unknown]=SGKL(Ns,U,V,SynStruct.Ysyn_ndist,Ysyn_unknown,Ysyn_known,Select,unknown_nodes,known_nodes,L_tilda,L);


    % Store results
    MSE_known_SGKL=MSE_known; % Approximation error of known signal samples
    MSE_unknown_SGKL=MSE_unknown; %Average estimation error of unknown signal samples

    save( [ saveFolder 'MSE_known_SGKL.mat' ] ,'MSE_known_SGKL');
    save( [ saveFolder 'MSE_unknown_SGKL.mat' ] ,'MSE_unknown_SGKL');

end






function [W,D,L,U,V]=formKNNGraph(locs,kNNnumber)

N=size(locs,1);
A=zeros(N,N);%adjacency matrix
W=zeros(N,N);%Weight matrix
orderedDistances=zeros(N,N);
indexes=zeros(N,N);
sigma=0.6;

for i=1:N
    setHolder=locs;

    diffHolder=locs(i,:)-setHolder;
    distHolder=sqrt(diffHolder(:,1).^2+diffHolder(:,2).^2);
    [orderedDistances(:,i), indexes(:,i)]=sort(distHolder);

    A(i,indexes(2:kNNnumber+1,i))=1;
    W(i,indexes(2:kNNnumber+1,i))=exp(-1*orderedDistances(2:kNNnumber+1,i).^2'/(2*sigma^2));

end

A=A/2+transpose(A)/2; % A : undirected graph
W=W/2+transpose(W)/2; % W : undirected graph

W(A>0 & A<1)=W(A>0 & A<1)*2;
A(A>0 & A<1)=A(A>0 & A<1)*2; % already symmetric parts would add up to 1 but nonsymmetricals would add up to 0.5

D=diag(sum(W,2));

L=eye(size(D,1))-inv(sqrtm(D))*W*inv(sqrtm(D));
[U,V] = eig(L);


[d,ind] = sort(diag(V));

Vs=d;
for i=1:N
    Us(:,i)=U(:,ind(i));
end

U=Us;
V=diag(Vs);


end

