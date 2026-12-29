function [MSE_known, MSE_unknown]=SGKL(N_vect,U,V,Ysyn_ndist,Ysyn_unknown,Ysyn_known,Select,unknown_nodes,known_nodes,L_tilda,L)

   

M=length(N_vect);
ite_main=1;

missing=1;

Y=Ysyn_ndist;


commonK=0;
for m=1:M
    commonK=commonK+size(Y{m,1},2);
end
commonK=commonK/M;

eta_mu=1;
eta_s=10^8;
eta_w=300/commonK *10^5;
eta_y=300/commonK *10;
eta_c=10;
eta_x=300/commonK *430; 


eta_all=[eta_mu;eta_s;eta_w;eta_y;eta_c;eta_x];

 while(1)
     [phi(:,ite_main),D(:,ite_main),Yresult(:,ite_main),X,historyHolder{ite_main},zHistoryHolder{ite_main}]=computeSGKLmodel(M,U,V,Y,L_tilda,L, ite_main, eta_w, N_vect,  Select, eta_y, eta_c ,eta_x,eta_mu,eta_s);
     Xcoefficient=X;
    
     [MSE_unknown(:,ite_main),MSE_known(:,ite_main),MSEold_unknown(:,ite_main),MSEold_known(:,ite_main),sorted_grapherror_unknown(:,ite_main),sorted_grapherror_known(:,ite_main),index_unknown(:,ite_main),index_known(:,ite_main)]=computeMSE(Y,Ysyn_known,Ysyn_unknown,Yresult,Xcoefficient,missing,M,ite_main,known_nodes,unknown_nodes,Select );
         

     ite_main=ite_main+1;
     if ite_main>size(Ysyn_unknown,2)
         break;
     end
 end
