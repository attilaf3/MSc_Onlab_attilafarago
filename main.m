% main kód, futtatáshoz, többi függvény meghívásához
% csomópontok és vezetékek tábláinak definiálása
% digraph


clc
clearvars


% Csomópontok
node_name = ["A1"; "A2"; "B1"; "B2"; "A3"; "B3"; "B4"; 
    "C1"; "C2"; "C3"; "C4"; "D1"; "D2"; "D3"; "D4"];

% lsqlin előtti
% node_ref_exp = [114.6666; 55.2255;-61.7903; -42.5794; 156.4802; -61.8938; -95.6438; 
%     71.0394;  83.0844; -45.1048; -114.9521; 56.8103; -115.3422; 112.0000; -112.0000];
% lsqlin utáni
% node_ref_exp =  [112.3090; 56.7615; -64.3279; -46.2087; 156.9740;-50.7015; -100.2711;
%     50.4504; 63.7553; -31.0219; -89.2722; 63.3465; -100.7891; 45.8177; -66.8218];

% egy másik, ezt használom
node_ref_exp = [69.1015; 97.9449; -7.6923; -74.9330; 206.7033; -69.3867; -205.0673;
       4.8491; 4.8491; -37.9992; -140.4158; 67.2079; -25.5223; 115.2099; -4.8491];

% % iva is legyen
% node_ref_exp = [178.9615; 0; 0; -132.1340; 166.2141; -117.1113; -222.3736;
%     0; 101.4521; 0; 0; 0; -18.7035; 86.0078; -42.3131];

node_zone = ["A";"A";"B";"B";"A";"B";"B";"C";"C";"C";"C";"D";"D";"D";"D"];

Node_table = table(node_name, node_ref_exp, node_zone,'VariableNames',{'Name', 'Reference export', 'Zone'})


% Vezetékek
edge_name = ["L1"; "L2"; "L3"; "L4"; "L5"; "L6"; "L7"; "L8"; "L9"; "L10"; "L11";
    "L12"; "L13"; "L14"; "L15"; "L16"; "L17"; "L18"; "L19"; "L20"; "L21"; "L22"];

edge_km = [150; 125; 175; 160; 100; 170; 140; 115; 145; 210; 180; 
    215; 135; 130; 230; 155; 150; 160; 165; 155; 145; 235];

edge_ohm = 0.3 * edge_km;

edge_s = ["A1"; "A2"; "B1"; "B2"; "B3"; "B1"; "B1"; "A2"; "A3"; "A1"; "C1";
    "C1"; "C2"; "C3"; "C4"; "C3"; "C2"; "D2"; "B3"; "B4"; "D3"; "D1"];

edge_t = ["A2"; "B1"; "B2"; "B4"; "B4"; "B3"; "A3"; "A3"; "C2"; "C1"; "C2";
    "C4"; "C3"; "C4"; "D1"; "D1"; "D2"; "D1"; "D2"; "D3"; "D4"; "D4"];

Edge_table = table([edge_s edge_t], edge_name, edge_ohm, ...
    'VariableNames',{'EndNodes', 'Name','Resistance'})


% Digraph
G = digraph(Edge_table,Node_table);
% [~,loc] = ismember(Edge_table.Name, G.Edges.Name);
% G.Edges(loc,:);
p = plotgraph(G,G.Nodes.Name, G.Edges.Name);

slack = "C3";
zones = unique(G.Nodes.Zone);
% GSK
gsk = zeros(height(G.Nodes), numel(zones));
for col = 1:width(gsk)
    zone_id = col;
    node_id = find(G.Nodes.Zone == zones(zone_id));
    gsk(node_id,col) = 1 / numel(node_id);
end
% lsqlin-hez a slackoszlopos gsk szükséges
gsk_for_lsqlin = gsk;

gsk(find(G.Nodes.Name == slack),:) = [];


% n2sPTDF, z2sPTDF függvény hívása
[n2sPTDF, z2sPTDF] = ptdf(G, Edge_table, slack, gsk);

% slack oszlop visszahelyezése a ptdf-be
slack_id = find(G.Nodes.Name == slack);
n2sPTDF_for_lsqlin = [n2sPTDF(:,1:slack_id-1), zeros(height(G.Edges),1), n2sPTDF(:,slack_id:end)];

% Fref
ref_exp = G.Nodes.("Reference export");
ref_exp(find(G.Nodes.Name == slack)) = [];
f_ref = n2sPTDF * ref_exp;
[~,loc]=ismember(G.Edges.Name, Edge_table.Name);
G.Edges.("Reference flow") = f_ref(loc);

% p_fref = plotgraph(G, G.Nodes.Name, G.Edges.("Reference flow"))
edgelabel = G.Edges.Name + ": " + compose('%.2f MW',G.Edges.("Reference flow"));
p_fref = plotgraph(G, G.Nodes.Name, edgelabel);

% lodf függvény hívása
LODF = lodf(n2sPTDF, slack, G, Edge_table);

% zero balance nettó pozíciók (zónák)
ref_net_pos = zeros(numel(zones),1);
for id = 1:height(ref_net_pos);
    node_id = find(G.Nodes.Zone == zones(id));
    ref_net_pos(id) = sum(G.Nodes.("Reference export")(node_id));
end

% zero balance áramlás
f_0 = f_ref - z2sPTDF * ref_net_pos;
[~,loc]=ismember(G.Edges.Name, Edge_table.Name);
G.Edges.("Zero balance reference flow") = f_0(loc);

% zero balance áramlás plot
% zero balance állapotbeli exportok: ref_exp_0
ref_exp_0 = ref_exp - gsk * ref_net_pos;
slack_id = find(G.Nodes.Name == slack);
ref_exp_0 = [ref_exp_0(1:slack_id-1); 0; ref_exp_0(slack_id:end)];
G.Nodes.("Zero balance reference export") = ref_exp_0;

p_f0 = plotgraph(G, G.Nodes.Name, G.Edges.("Zero balance reference flow"))

% f_max, min_ram, frm
f_max = 200;
min_ram = 0.7 * f_max;
frm = 0.1 * f_max;

% cbco előállítása
[CBCO_table, n2sPTDF_cont] = cbco(n2sPTDF_for_lsqlin, z2sPTDF, LODF, G, Edge_table, f_max, min_ram, frm, zones, ref_net_pos);

P_fullcbco = plotdomain(CBCO_table, zones, [2 3]);
% lsqlin
% new_node_ref_exp = new_node_exp_finder(CBCO_table, node_ref_exp, n2sPTDF_for_lsqlin, gsk_for_lsqlin, n2sPTDF_cont);

% presolve cbco
presolved_CBCO_table = presolve_cbco(CBCO_table, zones);
% Presolve eredményének ábrázolása
plotpresolve(CBCO_table, presolved_CBCO_table, zones, [1 2]);

% kritikusnak tűnő cbco-k
% true: saját logika, csak az amr-esek
% false: linprog + 80%-os megközelítés
critical_CBCO_table = critical(CBCO_table, presolved_CBCO_table, zones, true);
% validáció: mop-ok és túlterhelések meghatározása
% true: R sugarú környezetben
[critical_CBCO_table_R, mop_R] = validation(presolved_CBCO_table, critical_CBCO_table, zones, true, 150, ref_net_pos);
% false: teljes presolved domain
% [critical_CBCO_table, mop] = validation(presolved_CBCO_table, critical_CBCO_table, zones, false, 150, ref_net_pos);

% MOP ábrázolása
[~,id] = max(critical_CBCO_table_R.Overload_at_MOP);
CB = critical_CBCO_table_R.CB(id);
CO = critical_CBCO_table_R.CO(id);
node_exp_mop = node_ref_exp + gsk_for_lsqlin * (mop_R(:,id) - ref_net_pos);
p_mop = plotgraph_cbco(G, Edge_table, node_exp_mop, n2sPTDF_for_lsqlin, ...
    LODF, f_max, CB, CO, 1, zeros(height(G.Nodes),1));

mop_overload = mop_R(:,critical_CBCO_table_R.Overload_at_MOP > 0);
P_mop = plotmop(CBCO_table, zones, [1 2], ref_net_pos, 150, mop_overload);
% redispatch
[dp_table, redispatched_table, lsp_table] = redispatch(CBCO_table, node_ref_exp, ...
    gsk_for_lsqlin, n2sPTDF_cont, n2sPTDF_for_lsqlin, critical_CBCO_table_R, ...
    zones, ref_net_pos, mop_R, presolved_CBCO_table, 150);

% Redispatch ábrázolása
case_id = 2;
overloaded_id = find(critical_CBCO_table_R.Overload_at_MOP > 0);
rd_id = find(overloaded_id == id);
col = (case_id-1) * numel(overloaded_id) + rd_id;

% módosított csomóponti betáplálások
dp = dp_table{:,col};
node_exp_rd = redispatched_table{:,col};

% Redispatch előtti és utáni állapot
plotredispatch(G, Edge_table, node_exp_mop, node_exp_rd, n2sPTDF_for_lsqlin, ...
    LODF, f_max, CB, CO, 1, dp, case_id);

% iva
CBCO_with_iva = iva(CBCO_table, critical_CBCO_table_R, lsp_table);