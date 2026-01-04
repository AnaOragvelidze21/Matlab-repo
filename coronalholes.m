  flux_signed(i)=sum(sum(S_dep.*HMI_IM));
%     flux_signed_unc(i)=sum(sum(10.*S_dep+signed.*dS_dep));
    
    flux_signed(i)=sum(sum(S_dep.*abs(HMI_IM)));

%     flux_unsigned(i)=S_dep1(i).*unsigned(i);
%     flux_unsigned_unc(i)=sum(sum(10.*S_dep+unsigned.*dS_dep));
 
       
    flux_signed_spoca(i)=sum(sum(S_spoca.*HMI_IM)); 

    flux_unsigned_spoca(i)=sum(sum(S_spoca.*abs(HMI_IM)));
%     flux_unsigned_spoca_unc(i)=sum(sum((10*SPOCA_S)+(b_SPOCA.*SPOCA_dS)));
    
    flux_signed_non(i)=sum(sum(S_non.*HMI_IM));
    flux_unsigned_non(i)=sum(sum(S_non.abs(HMI_IM)));