function varargout=computeMSE(Y,Ysyn_known,Ysyn_unknown,Yresult,Xcoefficient,missing,M,ite_main,known_nodes,unknown_nodes,~ )


for m=1:M
    sum_error_ext1=0;
    sum_error_ext3=0;
    for i=1:size(Xcoefficient{m,ite_main},2)
        if missing==1
            ynew_unknown=Yresult{m,ite_main}(unknown_nodes{ite_main}{m,i}(:,1),i);
            sum_error_ext1=sum_error_ext1+((norm(Ysyn_unknown{ite_main}{m,i}-ynew_unknown))^2);
            
            ynew_known=Yresult{m,ite_main}(known_nodes{ite_main}{m,i}(:,1),i);
            sum_error_ext3=sum_error_ext3+((norm(Ysyn_known{ite_main}{m,i}-ynew_known))^2);
        else
            
            graph_error{m,1}(i,1)=(norm(Y{m,1}(:,i)-Yresult{m,1}(:,i)))^2/(norm(Y{m,1}(:,i)))^2;
            out{3,1}=graph_error;
        end
        
        
        
    end
   
    sum_error_ext2=sum(cellfun(@(x)sum(x.^2), Ysyn_unknown{ite_main}(m,:)));
    sum_error_ext4=sum(cellfun(@(x) sum(x.^2), Ysyn_known{ite_main}(m,:)));
    
    MSE_unknown(m,1)=( (sum_error_ext1)/sum_error_ext2);
    MSE_known(m,1)=( (sum_error_ext3)/sum_error_ext4);
    out{1,1}=MSE_unknown;
    out{2,1}=MSE_known;
   
    if missing==1
        MSEold_unknown(m)=NaN;
        MSEold_known(m)=NaN;
        out{3,1}=MSEold_unknown;
        out{4,1}=MSEold_known;
        
        [sorted_grapherror_unknown{m,1},index_unknown{m,1}]=sort([NaN NaN]);
        [sorted_grapherror_known{m,1},index_known{m,1}]=sort([NaN NaN]);

        out{5,1}=sorted_grapherror_unknown;
        out{6,1}=sorted_grapherror_known;
        
        out{7,1}=index_unknown;
        out{8,1}=index_known;
        
       
    end
   
end
for k = 1:nargout
    varargout{k} = out{k,1};
end