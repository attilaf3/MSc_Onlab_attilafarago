function [dp_table, redispatched_table, lsp_table] = redispatch(cbco_table, ref_exp, ...
    gsk_for_lsqlin, n2sPTDF_cont, n2sPTDF_for_lsqlin, critical_cbco_table, ...
    zones, ref_net_pos, np_mop, presolved_cbco_table, radius)


    % minden csomópont kap egy: delta+,delta- (döntési változó)
    % x = [delta+;delta-]
    
    % első eset: bármelyik csomópont bármennyivel
    
    % np = node2zone * x
    node2zone = (gsk_for_lsqlin>0)';

    % NP_mophoz tartozó csomóponti betáplálások
    % delta(node_exp) = gsk * delta(NP)
    node_exp_mop = ref_exp + gsk_for_lsqlin * (np_mop - ref_net_pos);
    
    % redispatch előtti áramlás (mop): F_mop = n2sPTDF * node_exp_mop
    % redispatch utáni: F_redispatch =n2sPTDF*(node_exp_mop + delta+ - delta-)
    % cél: F_redispatch < 0.9*Fmax = Fmax - FRM
    % n2sPTDF*(node_exp_mop + delta+ - delta-) < 0.9*Fmax
    % n2sPTDF*delta+ - n2sPTDF*delta- < 0.9*Fmax-n2sPTDF*node_exp_mop
    
    % n2sPTDF a teljes cbco-ra vonatkozik
    n2sPTDF_full = [n2sPTDF_for_lsqlin; -n2sPTDF_for_lsqlin; n2sPTDF_cont];
 
    Fmax = cbco_table.Fmax;  
        
    A = n2sPTDF_full;
    A_lp = [A, -A];
    
    % b-t a for cikluson belül adott cbco-ra

    % delták előjeles összege 0
    Aeq = [ones(1, height(ref_exp)), -ones(1, height(ref_exp))];
    beq = 0;

    % célfüggvény: redispatch minimalizálása
    f = ones(2*height(ref_exp),1);
    options = optimoptions("linprog", "Display", "none");

    % első eset: bármelyik csomópont bármennyivel

    lb_case1 = zeros(2*height(ref_exp),1);
    ub_case1 = inf(2*height(ref_exp),1);

    % második eset: bármelyik csomópont
    % korlátozott deltával

    lb_case2 = zeros(2*height(ref_exp),1);
    ub_case2 = 20 * ones(2*height(ref_exp),1);

    % harmadik eset: csak adott csomópontok vehetnek részt

    lb_case3 = lb_case2;
    ub_case3 = ub_case2;

    ub_case3([1 2 3 7 9 11 14]) = 0;
    ub_case3(height(ref_exp) + [1 2 3 7 9 11 14]) = 0;

    % negyedik eset: csak zónán belüli redispatch

    lb_case4 = lb_case2;
    ub_case4 = ub_case2;
    Aeq_case4 = [node2zone, -node2zone];
    beq_case4 = zeros(numel(zones),1);

    % redispatch csomóponti változtatásai
    dp_case1 = nan(height(ref_exp), height(critical_cbco_table));
    dp_case2 = dp_case1;
    dp_case3 = dp_case1;
    dp_case4 = dp_case1;
    
    % redispatch utáni csomóponti betáplálások
    redispatched_case1 = dp_case1;
    redispatched_case2 = dp_case1;
    redispatched_case3 = dp_case1;
    redispatched_case4 = dp_case1;
    
    % last safe point
    lsp_case1 = nan(numel(zones), height(critical_cbco_table));
    lsp_case2 = lsp_case1;
    lsp_case3 = lsp_case1;
    lsp_case4 = lsp_case1;

    for row = 1:height(critical_cbco_table)

        % csak azokra a kritikus cbco-kra, ahol a Fmop > 0.9Fmax (vagyis
        % overload >0)
        if critical_cbco_table.Overload_at_MOP(row) == 0
            continue
        else
           
            b = 0.9*Fmax - n2sPTDF_full * node_exp_mop(:,row);
            
            % első eset
            [x_case1, ~, exitflag_case1] = linprog(f,A_lp,b,Aeq,beq,lb_case1,ub_case1,options);
            
            if exitflag_case1 == 1
                dp_case1(:,row) = x_case1(1:height(ref_exp)) - x_case1(height(ref_exp)+1:end);
                redispatched_case1(:,row) = node_exp_mop(:,row) + dp_case1(:,row);
            else
               lsp_case1(:,row) = lsp(Fmax, presolved_cbco_table, critical_cbco_table, ...
               row, ref_exp, ref_net_pos, gsk_for_lsqlin, n2sPTDF_full, zones, ...
               Aeq, beq, lb_case1, ub_case1, np_mop(:,row));
            end

            % második eset
            [x_case2, ~, exitflag_case2] = linprog(f,A_lp,b,Aeq,beq,lb_case2,ub_case2,options);
            
            if exitflag_case2 == 1
                dp_case2(:,row) = x_case2(1:height(ref_exp)) - x_case2(height(ref_exp)+1:end);
                redispatched_case2(:,row) = node_exp_mop(:,row) + dp_case2(:,row);
            else
                lsp_case2(:,row) = lsp(Fmax, presolved_cbco_table, critical_cbco_table, ...
                row, ref_exp, ref_net_pos, gsk_for_lsqlin, n2sPTDF_full, zones, ...
                Aeq, beq, lb_case2, ub_case2, np_mop(:,row));
            end

            % harmadik eset
            [x_case3, ~, exitflag_case3] = linprog(f,A_lp,b,Aeq,beq,lb_case3,ub_case3,options);
            
            if exitflag_case3 == 1
                dp_case3(:,row) = x_case3(1:height(ref_exp)) - x_case3(height(ref_exp)+1:end);
                redispatched_case3(:,row) = node_exp_mop(:,row) + dp_case3(:,row);
            else
                lsp_case3(:,row) = lsp(Fmax, presolved_cbco_table, critical_cbco_table, ...
                row, ref_exp, ref_net_pos, gsk_for_lsqlin, n2sPTDF_full, zones, ...
                Aeq, beq, lb_case3, ub_case3, np_mop(:,row));
            end

            % negyedik eset
            [x_case4, ~, exitflag_case4] = linprog(f,A_lp,b,Aeq_case4,beq_case4,lb_case4,ub_case4,options);
            
            if exitflag_case4 == 1
                dp_case4(:,row) = x_case4(1:height(ref_exp)) - x_case4(height(ref_exp)+1:end);
                redispatched_case4(:,row) = node_exp_mop(:,row) + dp_case4(:,row);
            else
                lsp_case4(:,row) = lsp(Fmax, presolved_cbco_table, critical_cbco_table, ...
                row, ref_exp, ref_net_pos, gsk_for_lsqlin, n2sPTDF_full, zones, ...
                Aeq_case4, beq_case4, lb_case4, ub_case4, np_mop(:,row));
            end

        end
    
    end

    id = critical_cbco_table.Overload_at_MOP > 0;
    cbco_names = critical_cbco_table.CB(id) + "_" + critical_cbco_table.CO(id);
    
    col_names = ["Case1_" + cbco_names; "Case2_" + cbco_names; "Case3_" + cbco_names; 
        "Case4_" + cbco_names];
    
    % kimenetek
    dp_table = array2table([dp_case1(:,id), dp_case2(:,id), dp_case3(:,id), dp_case4(:,id)], ...
        'VariableNames', col_names);
    
    redispatched_table = array2table([redispatched_case1(:,id), redispatched_case2(:,id), ...
        redispatched_case3(:,id), redispatched_case4(:,id)], 'VariableNames', col_names);
    
    lsp_table = array2table([lsp_case1(:,id), lsp_case2(:,id), lsp_case3(:,id), ...
        lsp_case4(:,id)], 'VariableNames', col_names);
end
    