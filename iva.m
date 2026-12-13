function [cbco_with_iva] = iva(cbco_table, critical_cbco_table, lsp_table)

    % cél, hogy az iva-val kiegészített korlát egyenese átmenjen az adott
    % lsp-n
    % nyilván adott iva alkalmazása befolyásol más korlátot 
    
    % tehát: z2sPTDF * LSP = RAM - IVA
    % IVA = RAM - z2sPTDF * LSP
    cbco_with_iva = cbco_table;

    % mind a 4 esethez
    iva_case1 = zeros(height(cbco_table),1);
    iva_case2 = iva_case1;
    iva_case3 = iva_case1;
    iva_case4 = iva_case1;

    % teljes cbco-hoz viszonyítás, valószínűleg ezután újabb presolve jönne
    cbco_names = cbco_table.CB + "_" + cbco_table.CO;
    critical_cbco_names = critical_cbco_table.CB + "_" + critical_cbco_table.CO;
    
    [~,id] = ismember(critical_cbco_table(:,1:10), cbco_table(:,1:10));

    for row = 1:height(critical_cbco_table)

        if critical_cbco_table.Overload_at_MOP(row) == 0
            continue
        else

            z2sPTDF = table2array(cbco_table(id(row),3:6));
            RAM = cbco_table.RAM(id(row));

            lsp_case1 = lsp_table.("Case1_" + critical_cbco_names(row));
            lsp_case2 = lsp_table.("Case2_" + critical_cbco_names(row));
            lsp_case3 = lsp_table.("Case3_" + critical_cbco_names(row));
            lsp_case4 = lsp_table.("Case4_" + critical_cbco_names(row));
            
            % ha NaN, akkor elég volt a redispatch potenciál
            % ha valós szám, akkor, kell IVA
            % első eset
            if all(~isnan(lsp_case1))
                iva_case1(id(row)) = max(0,RAM - z2sPTDF*lsp_case1);
            end

            % második eset
            if all(~isnan(lsp_case2))
                iva_case2(id(row)) = max(0,RAM - z2sPTDF*lsp_case2);
            end

            % harmadik eset
            if all(~isnan(lsp_case3))
                iva_case3(id(row)) = max(0,RAM - z2sPTDF*lsp_case3);
            end

            % negyedik eset
            if all(~isnan(lsp_case4))
                iva_case4(id(row)) = max(0,RAM - z2sPTDF*lsp_case4);
            end
        end
    end

    cbco_with_iva.IVA_case1 = iva_case1;
    cbco_with_iva.IVA_case2 = iva_case2;
    cbco_with_iva.IVA_case3 = iva_case3;
    cbco_with_iva.IVA_case4 = iva_case4;

end