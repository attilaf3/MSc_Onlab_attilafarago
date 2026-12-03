function [np_lsp] = lsp(Fmax, presolved_cbco_table, critical_cbco_table, ...
    row, ref_exp, ref_net_pos, gsk_for_lsqlin, n2sPTDF_full, zones, radius, ...
    Aeq, beq, lb, ub)

    % LSP: lényegében az az NP, amely az adott CBCO-t a lehető legjobban
    % terheli, és még elérhető elég redispatch potenciál ennek kezelésére
    % domain szempontjából ezen fog átmenni a korlát iva alkalmazás után
    % döntési változók: x = [LSP; delta+; delta-]

    % korlátok: presolved, LSP a domainen belül helyezkedik el
    % z2sPTDF * NP <= RAM
    % deltákhoz ide 0-kat

    z2sPTDF = table2array(presolved_cbco_table(:,3:6));

    A_domain = [z2sPTDF, zeros(height(presolved_cbco_table),2*height(ref_exp))];
    b_domain = presolved_cbco_table.RAM;   

    % deltákhoz is korlát (lsp-t találja meg, nem a mop-ot)
    % node_exp = ref_exp + gsk * (LSP - ref_net_pos)
    % F_redispatch = n2sPTDF * (node_exp + delta+ - delta-)
    % F_redispatch <= 0.9*Fmax

    % n2sPTDF*gsk*LSP + n2sPTDF*delta+ - n2sPTDF*delta-
    % <= 0.9*Fmax - n2sPTDF*(ref_exp - gsk*ref_net_pos)

    A_redispatch = [n2sPTDF_full * gsk_for_lsqlin, n2sPTDF_full, -n2sPTDF_full];
    b_redispatch = 0.9*Fmax - n2sPTDF_full * (ref_exp - gsk_for_lsqlin * ref_net_pos);

    A_lsp = [A_domain; A_redispatch];
    b_lsp = [b_domain; b_redispatch];


    % egyensúlyi korlátok: nettó pozícióra és deltákra
    Aeq_lsp = [ones(1,numel(zones)), zeros(1,2*height(ref_exp)); zeros(size(Aeq,1),numel(zones)), Aeq];
    beq_lsp = [0; beq];


    % alsó és felső korlátok: LSP-re nincs, deltákra az adott esettől
    % függően
    lb_lsp = [-inf(numel(zones),1); lb];
    ub_lsp = [ inf(numel(zones),1); ub];

    % célfüggvény: adott CBCO áramlásának maximalizálása
    % maxflow = z2sPTDF * NP
    f = [-table2array(critical_cbco_table(row,3:6))'; zeros(2*height(ref_exp),1)];

    % mop-nál is benne volt (biztos, ami biztos alapon)
    A_soc = [eye(numel(zones)), zeros(numel(zones),2*height(ref_exp))];
    b_soc = ref_net_pos;
    d_soc = zeros(numel(zones)+2*height(ref_exp),1);
    gamma = -radius;
    soc = secondordercone(A_soc,b_soc,d_soc,gamma);

    options = optimoptions("coneprog","Display","none");
    [x, ~, ~] = coneprog(f,soc,A_lsp,b_lsp, Aeq_lsp,beq_lsp,lb_lsp,ub_lsp,options);

    % LSP-hez tartozó nettó pozíció
    np_lsp = x(1:numel(zones));

end