function [critical_cbco_table, mop] = validation(presolved_cbco_table, critical_cbco_table, zones, local, radius, ref_net_pos)

    % f0 = fref-z2sPTDF*NP
    % adott NP-kre:
    % f = f0 + z2sptdf*np
    % végigmegyünk az összes cbco-n (stbc)
    % és maximalizáljuk az adott f(cbco) = f0+z2sPTDF*NP(CBCO)-t
    % betartva a korlátokat (presolved)
    % majd pedig a túlterhelést nézzük meg, és a legnagyobbat összevetjük a
    % RAM0-val
    
    mop = [];
    overload = [];
    % presolved
    A = table2array(presolved_cbco_table(:,3:6));

    Aeq = ones(1,numel(zones));
    beq = 0;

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

        
    % jobb oldal
    b = presolved_cbco_table.RAM;

    for row=1:height(critical_cbco_table)
        
        % sort választunk ki, de oszlopvektorként kell szorozni x-el
        % nem a presolved, hanem a critical
        f = table2array(critical_cbco_table(row,3:6))';

        if local
            [x, fval,~] = coneprog(-f,soc,A,b,Aeq,beq,[],[],options);
        else
            [x, fval, ~] = linprog(-f, A, b, Aeq, beq, [], [], options);
        end
          

        % F(mop, cbco) = F0(cbco) + PTDF(cbco)*NP(mop,cbco)
        F_mop = critical_cbco_table.F0(row) - fval;
        % RAM0(cbco) = Fmax - FRM - F0(cbco)
        % overload(cbco) = F(mop, cbco) - (Fmax - FRM)
        % overload(cbco) = PTDF(cbco)*NP(mop,cbco) - RAM0(cbco)
        % overload(cbco) = PTDF(cbco)*NP(mop,cbco) + F0(cbco) - Fmax + FRM
        % overload(cbco) = F(mop,cbco) - (Fmax - FRM)
        Fmax = critical_cbco_table.Fmax(row);
        FRM = critical_cbco_table.FRM(row);
        
        overload(end+1,1)= max(0, F_mop - (Fmax - FRM));
        mop(:,row) = x;
    end

    critical_cbco_table.Overload_at_MOP = overload;

    % redispatch először

    % utána IVA


end