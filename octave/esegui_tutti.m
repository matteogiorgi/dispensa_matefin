% ESEGUI_TUTTI  Esegue tutti gli esempi e salva l'output in output/.
pkg load statistics  % normcdf
script = {'es_eulero', 'es_black_scholes', 'es_monte_carlo'};
script = [script, {'es_differenze_finite', 'es_vol_implicita'}];
script = [script, {'es_binomiale', 'es_cev', 'es_basket'}];
for k = 1:numel(script)
    nome = script{k};
    fid = fopen(fullfile('output', [nome, '.txt']), 'w');
    fprintf(fid, '%s', evalc(nome));
    fclose(fid);
    fprintf('eseguito %s\n', nome);
end
