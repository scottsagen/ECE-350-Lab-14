% Pole-Zero Plot
%
% Plots the pole-zero diagram for the continuous LTI system with
%    H(s)=b(s)/a(s).
% Zeros are plotted as 'o' and poles are plotted as 'x' in the s-plane.
% Optional argument ROC defines one point in the ROC
%
% SYNTAX:
%   [ps,zs] = cpzplot(b,a,ROC)
% INPUTS:
%     b      transfer function numerator coefficients
%     a      transfer function denominator coefficients
%     ROC    (optional) location in complex s-plane where ROC should be
%             shaded.
% OUTPUTS:
%     ps    list of pole values for transfer function defined by a and b
%     zs    list of pole values for transfer function defined by a and b

% Based on an idea from
%   B. Hutchins, EE425, Cornell Univ. Fall 1993
% This function is SIGNFICANTLY different though.

function [ps_out, zs_out] = cpzplot(b,a,ROC)

ps = roots(a); % determines poles
zs = roots(b); % determines zeros
ps = ps(:); % make into column vector
zs = zs(:); %make into column vector

MaxI = max(abs(imag([ps;zs;j]))); % Determine size of diagram
MaxR = max(abs(real([ps;zs;j]))); 
MaxTot = max(MaxR,MaxI);
plot([0 0],1.5*[-MaxTot MaxTot],'k',  'linewidth',1.5); % Plot the real and imag axes
hold on
if nargin>2,    % ROC optional
     if (any(real(ps)<ROC)) % Any poles to left?
         lpole = max(real(ps(real(ps)<ROC)));
         % plot([lpole lpole],1.5*[-MaxI MaxI],'k--');
     else
         lpole=-MaxTot*1.5;
     end
     if (any(real(ps)>ROC)) % Any poles to right?
         rpole = min(real(ps(real(ps)>ROC)));
     else
         rpole=MaxTot*1.5;
     end
%      lpole,rpole
     h=fill([lpole lpole rpole rpole],[-MaxTot MaxTot MaxTot -MaxTot]*1.5,'y');

     text(ROC,-1.25*MaxTot,'ROC') % Label the ROC
 end
 text(0,1.5*MaxTot,' Im')
 plot([0 0],1.5*[-MaxTot MaxTot],'k', 'linewidth',1.5); hold on
 plot(1.5*[-MaxTot MaxTot],[0 0],'k', 'linewidth',1.5); % Plot the real and imag axes
 text(1.5*MaxTot,0,' Re')
 plot(real(zs),imag(zs),'ro', 'linewidth',1.5,'markersize',8); % Plot zeros
 plot(real(ps),imag(ps),'mx', 'linewidth',1.5,'markersize',9); % Plot poles
 axis('equal'); % Make square aspect ratio
 axis('image')
 grid
 title('Complex Plane');
 hold off
 figure(gcf)
 
if nargout >0,
  ps_out=ps;
  zs_out=zs;
end