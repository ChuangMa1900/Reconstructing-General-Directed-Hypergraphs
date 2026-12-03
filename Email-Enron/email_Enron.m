function email_Enron
clc
clear

modulePath = fullfile(pwd,'MDL_Network_Reconstruction');
addpath(modulePath);
load email_Enron_network


maxOrder=length(M)+1;
minsup=3;
blockFactor=1000000;
k_max=1000000;

tt=2
k=1; %没有随机性所以不用多次实验
res_all=cell(k,length(tt));
for j=1:k
    for i=1:length(tt)
        t=tt(i);
        S = generate_low_resolution_data_from_high_resolution_time(SS,timestamps,t);
        res_ERR=[];
        res_F1=[];
        res_L=[];
        [CT,~,~] = Reconstruct_Network_topk_global(S,N,maxOrder,minsup,M);
        L = calculate_network_description_length(CT,S,N);
        [ERR,F1] = calculate_network_reconstruction_metrics(edges_matrix,CT);
        [ERR_Order,F1_Order] = calculate_network_f1_by_order(edges_matrix,CT);
        res_ERR=[res_ERR;[ERR_Order,ERR]]
        res_F1=[res_F1;[F1_Order,F1]]
        res_L=[res_L;L]


        [CT,~,~] = Reconstruct_Network_topk_by_order(S,N,maxOrder,minsup,M);
        L = calculate_network_description_length(CT,S,N);
        [ERR,F1] = calculate_network_reconstruction_metrics(edges_matrix,CT);
        [ERR_Order,F1_Order] = calculate_network_f1_by_order(edges_matrix,CT);
        res_ERR=[res_ERR;[ERR_Order,ERR]]
        res_F1=[res_F1;[F1_Order,F1]]
        res_L=[res_L;L]



        [CT,L,~,~] = MDL_Reconstruct_Network(S,N,maxOrder,minsup,blockFactor,k_max);
        [ERR,F1] = calculate_network_reconstruction_metrics(edges_matrix,CT);
        [ERR_Order,F1_Order] = calculate_network_f1_by_order(edges_matrix,CT);
        res_ERR=[res_ERR;[ERR_Order,ERR]]
        res_F1=[res_F1;[F1_Order,F1]]
        res_L=[res_L;L]
        res_all{j,i}=[res_F1,res_L,res_ERR]
        save email_Enron_2_res  res_all
    end
end


