function [critical_cbco_table] = critical(cbco_table, presolved_cbco_table, ...
    zones, with_only_amr)
    

    % kritikusnak tűnő cbco-k kigyűjtése a teljesből   
    % (F0(cbco) + max_flow(cbco))/Fmax > 0.8
    % max_flow(cbco) = max(PTDF*NP)

    critical_cbco_table = [];
    row_to_stbc = [];

    % korlátnak elég lehet a presolved (domain ugyanaz)
    A = table2array(presolved_cbco_table(:,3:6));
    b = presolved_cbco_table.RAM;
    Aeq = ones(1,numel(zones));
    beq = 0;
    lb = [];
    ub = [];
   
    options = optimoptions('linprog', 'Display','none');
    
    % vizsgált cbco-k: teljes cbco_table mindegyike
    for cbco = 1:height(cbco_table)
        
        % oszlopvektorként kell, viszont nem az A(cbco,:)', mert az a
        % presolved, hanem a teljes cbco-ból
        f = table2array(cbco_table(cbco,3:6))';
        [~, fval, ~] = linprog(-f,A,b,Aeq,beq,lb,ub,options);
        
        max_flow_cbco = -fval;
        if cbco_table.F0(cbco) + max_flow_cbco > 0.8* cbco_table.Fmax(cbco)
            row_to_stbc(end+1,1) = cbco;
        end

    end

    % saját logika (csak amr-es cbco-k kiválasztása a táblázatból)
    if with_only_amr
        critical_cbco_table = cbco_table(cbco_table.AMR > 0,:);
    % 80%-os
    else
        critical_cbco_table = cbco_table(row_to_stbc,:);  
    end


         
end