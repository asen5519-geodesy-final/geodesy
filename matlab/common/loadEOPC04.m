function eop = loadEOPC04(filename)
% loadEOPC04 Reads the IERS EOP 20 C04 file (eopc04_20.dPsi_dEps.12h.1984-now.txt).
%
% Columns used (see the file header):
%   1-4 : YR MM DD HH,  5 : MJD,  6-7 : x("), y("),  13 : LOD(s)
%
% Output struct:
%   eop.mjd : [N x 1] Modified Julian Date
%   eop.t   : [N x 1] decimal year (Julian years from J2000.0)
%   eop.xp  : [N x 1] polar motion x [arcsec]
%   eop.yp  : [N x 1] polar motion y [arcsec]
%   eop.LOD : [N x 1] excess length of day [s]

arguments
    filename (1,1) string
end

D = readmatrix(filename, 'FileType', 'text', 'CommentStyle', '#');

eop.mjd = D(:, 5);
eop.t   = 2000 + (eop.mjd - 51544.5) / 365.25;
eop.xp  = D(:, 6);
eop.yp  = D(:, 7);
eop.LOD = D(:, 13);
end
