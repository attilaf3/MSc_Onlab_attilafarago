function [cbco_with_iva, mop] = validation(presolved_cbco_table, stbc_cbco_table, zones, local, radius, ref_net_pos)

    cbco_with_iva = presolved_cbco_table;
    iva = zeros(height(cbco_with_iva),1);
    % f0 = fref-z2sPTDF*NP
    % adott NP-kre:
    % f = f0 + z2sptdf*np
    % végigmegyünk az összes cbco-n (stbc)
    % és maximalizáljuk az adott f(cbco) = f0+z2sPTDF*NP(CBCO)-t
    % betartva a korlátokat (presolved)
    % majd pedig a túlterhelést nézzük meg, és a legnagyobbat összevetjük a
    % RAM0-val

    overload = zeros(height(stbc_cbco_table),1);
    cbco_with_iva.IVA = iva;
    % presolved
    A = table2array(cbco_with_iva(:,3:6));

    Aeq = ones(1,numel(zones));
    beq = 0;

    mop = [];

    if local
        % másodrendű kúpfeltétel
        % norma(NP - ref_net_pos) <= sugár
        % norma(Asoc * x - bsoc) <= dsoc'*x - gamma
        A_soc = eye(numel(zones));
        b_soc = ref_net_pos;
        d_soc = zeros(numel(zones),1);
        gamma = -radius;

        soc = secondordercone(A_soc,b_soc,d_soc,gamma);

        options = optimoptions('coneprog', 'Display','none');
    else
        options = optimoptions('linprog', 'Display','none');
    end

    % while true  
        
    % jobb oldal
    % ram0 + amr - iva = ram - iva
    b = cbco_with_iva.RAM - cbco_with_iva.IVA;

    for row=1:height(stbc_cbco_table)
        
        % sort választunk ki, de oszlopvektorként kell szorozni x-el
        % nem a presolved, hanem az stbc
        f = table2array(stbc_cbco_table(row,3:6))';

        if local
            [x,fval,~] = coneprog(-f,soc,A,b,Aeq,beq,[],[],options);
        else
            [x, fval, ~] = linprog(-f, A, b, Aeq, beq, [], [], options);
        end
          
        overload(row) = -fval - stbc_cbco_table.RAM0(row);
        mop(:,row) = x;
    end
    
    % max_overload = max(overload);
    % max_overload_id = find(overload == max_overload);
    

    % redispatch először

    % utána IVA


    % % kell egy kis érték, különben beragadna a ciklus
    % if max_overload > 0.001
    %     cbco_with_iva.IVA(max_overload_id) = cbco_with_iva.IVA(max_overload_id) + max_overload;
    % else
    %     break
    % end

    % end

end