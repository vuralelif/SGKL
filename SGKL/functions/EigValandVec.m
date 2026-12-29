function [eigVectorS,eigValueS,Laplacian]=EigValandVec(W,N,m)
% Finding Laplacian and its Eigenvalues and EigenVectors
% N=[]; Graph with N nodes
% W=Weight matrix
for i=1:N(m)
    sum=0;
    for j=1:N(m)
        sum=sum+W{m,1}(i,j);
    end
    Degree(i)=sum;
end
dDeg=diag(Degree);
Laplacian=eye(N(m))-(inv(sqrtm(dDeg))*W{m,1}*inv(sqrtm(dDeg)));
[eigVec,eigValue] = eig(Laplacian);
[d,ind] = sort(diag(eigValue));
eigValueS=d;
for i=1:N(m)
    eigVectorS(:,i)=eigVec(:,ind(i));
end


