disemb_mc_mkcoh; 

% 
sendshell_single('disemb_mc_estimatecoh', '12:00:00');

disemb_mc_backfit; 

disemb_mc_plots; 

disemb_mc_Rprep; 

sendshell_single('embhypno_mc_functionalconnectivity', '04:00:00'); 

