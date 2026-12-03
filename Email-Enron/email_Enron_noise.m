function email_Enron_noise(k,id)
rng(id,'twister');
rngState = rng;

modulePath = fullfile(pwd,'MDL_Network_Reconstruction');
addpath(modulePath);
load email_Enron_network
saveName = sprintf('email_Enron_4_res_noise_%d.mat',id);

rho_all=0:0.1:1;
maxOrder=length(M)+1;
minsup=3;
blockFactor=1000000;
k_max=1000000;

t=4;
res_all=cell(k,length(rho_all));
E_all=cell(k,length(rho_all));
SS_all=cell(k,1);
for j=1:k
      SS1 = generate_low_resolution_data_from_high_resolution_time(SS,timestamps,t);
      SS_all{j}=SS1;
    for i=1:length(rho_all)
        rho=rho_all(i);
        S=add_low_resolution_noise(SS1,N,rho);    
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



        [CT,L,~,E_Order] = MDL_Reconstruct_Network(S,N,maxOrder,minsup,blockFactor,k_max);
        [ERR,F1] = calculate_network_reconstruction_metrics(edges_matrix,CT);
        [ERR_Order,F1_Order] = calculate_network_f1_by_order(edges_matrix,CT);
        res_ERR=[res_ERR;[ERR_Order,ERR]]
        res_F1=[res_F1;[F1_Order,F1]]
        res_L=[res_L;L]
        res_all{j,i}=[res_F1,res_L,res_ERR]
        E_all{j,i}=E_Order; 
        save(saveName,'res_all','rho_all','t','E_all','SS_all','rngState');
    end
end


