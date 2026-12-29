%% Creating a WEIGHT MATRIX with given specifications
function W=RandomNodesGen(N,v,p,sigma)
rng(1)

V=rand(2,N);
Dst=dist(V);
W=exp(-(Dst.^2/(2*(sigma^2))));
W(Dst==0)=0;
W(W<v)=0;
for i=1:N
    for j=i:N
        prob=rand;
        if prob>p
            W(i,j)=0;
        end
        W(j,i)=W(i,j);
    end
end
end
