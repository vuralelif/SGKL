function [Ysyn_known,Ysyn_unknown,known_nodes,unknown_nodes,Select]=missing_data_S(per,Y,ite,N)

M=length(N);


percentage=per/100;


for m=1:M
    for test_ite=1:ite(m)
        sorted_r(test_ite,:)=produce_unknown_data(N(m),1,percentage);
        j=test_ite;
        while(test_ite>=2)
            j=j-1;
            if j<=0
                break
            end
            lia=ismember(sorted_r(test_ite,:),sorted_r(j,:));
            cond1=sum(lia,2);
            if cond1==size(sorted_r,2)
                sorted_r(test_ite,:)=produce_unknown_data(N(m),1,percentage);
                j=test_ite;
            end
        end
        unknown_nodes{m,test_ite}=sorted_r(test_ite,:)';
        clear sorted_r;
    end
end
for m=1:M
    for test_ite=1:ite(m)
        I=eye(N(m));
        I(unknown_nodes{m,test_ite}(:,1),:)=[];
        Select{m,test_ite}=sparse(I);
        Ysyn_known{m,test_ite}=Select{m,test_ite}*Y{m}(:,test_ite);
        Ysyn_unknown{m,test_ite}=Y{m}(unknown_nodes{m,test_ite}(:,1),test_ite);
        
        j=1;
        for i=1:N(m)
            if nnz(Select{m,test_ite}(:,i))==1
                known_nodes{m,test_ite}(j,1)=i;
                j=j+1;
            end
        end
    end
end
    
function r=produce_unknown_data(N,m,percentage)
         N_percentage(m)=N(m)*percentage;
         r=round(rand*(N(m)-1)+1);
         for i=1:N_percentage(m)-1;
             b=round(rand*(N(m)-1)+0.5);
             L=ismember(r,b);
             cond=sum(L);
             while cond
                 b=round(rand*(N(m)-1)+0.5);
                 L=ismember(r,b);
                 cond=sum(L);
             end
             r=[r b];
             r=sort(r);
         end
     end
    
    
end
