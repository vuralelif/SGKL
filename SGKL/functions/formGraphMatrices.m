function [D,L,U,V] = formGraphMatrices(W)

N=size(W,1);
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