function photons = intensity2photon(intensity, params)

% Check if params is a struct or array
if isstruct(params)
    % Extract parameters from struct
    gain = params.gain;        % electrons/ADU
    QE = params.QE;            % Quantum efficiency
else
    % Extract parameters from array
    gain = params(1);          % electrons/ADU
    QE = params(2);            % Quantum efficiency
end

% Convert intensity to photon counts
electrons = intensity * gain;  % Convert counts to electrons
photons = electrons / QE;      % Convert electrons to photons

end
