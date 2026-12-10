function K = make_K(scenario, sQ, sD, f)
m = numel(sQ);
switch scenario
    case 'M1'                  % random dropout: lose a fraction f
        K = sort(randperm(m, round((1-f)*m)));              
    case 'M2'                  % blocked top side
        K = find(sQ ~= 1 & sD ~= 1);               
    case 'M3'                  % one-sided access
        K = find(ismember(sQ,[3 4]) & ismember(sD,[3 4]));       
end
end