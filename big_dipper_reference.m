function Ref = bigDipperReference()
% Returns reference angular distances and ratios for Big Dipper stars
% using RA/Dec (ICRS, J2000).
%
% Output:
%   Ref.names      - star names
%   Ref.theta      - NxN angular distances (radians)
%   Ref.theta_deg  - NxN angular distances (degrees)
%   Ref.ratios     - NxN distance ratios (relative to Dubhe-Merak)
%   Ref.refPair    - reference pair indices [Dubhe Merak]

    Ref.names = {'Dubhe','Merak','Phecda','Megrez','Alioth','Mizar','Alkaid'};

    % RA [h m s]
    RA = [
        11 03 43.67152
        11 01 50.4797515135
        11 53 49.8473166
        12 15 25.5598467041
        12 54 01.7495922
        13 23 55.54048
        13 47 32.43776
    ];

    % Dec [deg arcmin arcsec]
    Dec = [
        +61 45 03.7249
        +56 22 56.761138187
        +53 41 41.135025
        +57 01 57.421119850
        +55 57 35.362645
        +54 55 31.2671
        +49 18 47.7602
    ];

    % Convert to radians
    ra  = hms2rad(RA);
    dec = dms2rad(Dec);

    % Angular separations
    Theta = pairwiseAngularSep(ra, dec);

    % Reference: Dubhe-Merak
    refA = 1; refB = 2;
    thetaRef = Theta(refA, refB);

    Ref.theta = Theta;
    Ref.theta_deg = Theta * (180/pi);
    Ref.ratios = Theta / thetaRef;
    Ref.refPair = [refA refB];
end



%% HELPER FUNCTIONS
function ra = hms2rad(RA)
% RA in [h m s] to radians
    ra_deg = 15*(RA(:,1) + RA(:,2)/60 + RA(:,3)/3600);
    ra = ra_deg * pi/180;
end

function dec = dms2rad(Dec)
% Dec in [deg arcmin arcsec] to radians
    s = sign(Dec(:,1)); s(s==0)=1;
    dec_deg = Dec(:,1) + s.*(Dec(:,2)/60 + Dec(:,3)/3600);
    dec = dec_deg * pi/180;
end

function Theta = pairwiseAngularSep(ra, dec)
% Pairwise angular separations (radians)
    N = numel(ra);
    Theta = zeros(N,N);
    for i=1:N
        for j=i+1:N
            c = sin(dec(i))*sin(dec(j)) + ...
                cos(dec(i))*cos(dec(j))*cos(ra(i)-ra(j));
            c = max(-1,min(1,c));
            Theta(i,j) = acos(c);
            Theta(j,i) = Theta(i,j);
        end
    end
end
