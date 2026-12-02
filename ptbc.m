function [ptbc_cbco_table, mop] = ptbc(stbc_cbco_table, presolved_cbco_table, zones, ref_net_pos, radius)
    
    % proved to be critical: azok a cbco-k, ahol a legnagyobb áramlás 90% feletti
    % referencia környezete figyelembe véve
    
    ptbc_cbco_table = [];
    mop = [];
    row_to_ptbc = [];

    % korlátnak a presolved
    A = table2array(presolved_cbco_table(:,3:6));
    b = presolved_cbco_table.RAM;
    Aeq = ones(1,numel(zones));
    beq = 0;
    lb = [];
    ub = [];

    % másodrendű kúpfeltétel
    % norma(NP - ref_net_pos) <= sugár
    % norma(Asoc * x - bsoc) <= dsoc'*x - gamma
    A_soc = eye(numel(zones));
    b_soc = ref_net_pos;
    d_soc = zeros(numel(zones),1);
    gamma = -radius;
    soc = secondordercone(A_soc,b_soc,d_soc,gamma);
    
    options = optimoptions('coneprog', 'Display','none');
    
    % vizsgált cbco-k: teljes cbco_table mindegyike
    for cbco = 1:height(stbc_cbco_table)
        
        % oszlopvektorként kell, viszont nem az A(cbco,:)', mert az a
        % presolved, hanem az stbc_cbco-ból
        f = table2array(stbc_cbco_table(cbco,3:6))';
        [x,fval,~] = coneprog(-f,soc,A,b,Aeq,beq,[],[],options);
        
        max_flow_cbco = -fval;
        % proved to be critical
        if stbc_cbco_table.F0(cbco) + max_flow_cbco > 0.9* stbc_cbco_table.Fmax(cbco)
            row_to_ptbc(end+1,1) = cbco;
            % mop csak a ptbc-nél
            mop(:,end+1) = x;
        end

    end

    ptbc_cbco_table = stbc_cbco_table(row_to_ptbc,:);  

end