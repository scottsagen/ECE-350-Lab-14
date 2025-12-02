% Discrete Pole/Zero Plot
%   Plots the pole-zero diagram for the discrete-time system function 
%     H(z)=b(z)/a(z) 
%   defined by numerator and denominator polynomials b and a.
%   Zeros are plotted as 'o' and poles are plotted as 'x' in the z-plane.
%
% SYNTAX:
%   [ps,zs]=dpzplot(b,a,ROC)
% INPUTS:
%   a     coefficients of the denominator of the system transfer fucntion.
%   b     coefficients of the numerator of the system transfer fucntion.
%   ROC   (optional) the coordinates specified by a scalar complex value of
%         one point in the ROC of interest to indicate which ROC should be shaded. 
% OUTPUTS:
%   ps    a list of the poles of the transfer function.
%   zs    a list of the zeros of the transfer function.
function [ps_out,zs_out] = dpzplot(b,a,ROC)

la = length(a);
lb = length(b);
if (la>lb),
    b=[b zeros(1,la-lb)];
elseif (lb>la),
    a=[a zeros(1,lb-la)];
end
ps = roots(a);
zs = roots(b);
mx = max(abs([ps' zs' 1]))*1.25;

% Determine size of diagram
MaxAbs=max(abs([ps;zs;1]));

w=0:.1:(2*pi);
w=[w w(1)];
unit_x=cos(w);
unit_y=sin(w);

if nargin>2,    % ROC optional
     if (any(abs(ps)<abs(ROC))) % Any poles inside?
         min_pole = max(abs(ps(abs(ps)<abs(ROC))));
     else
         min_pole=0;
     end
     if (any(abs(ps)>abs(ROC))) % Any poles outside?
         max_pole = min(abs(ps(abs(ps)>abs(ROC))));
     else
         max_pole=-1;
     end
     if  max_pole ~= -1,
         h=fill([min_pole*unit_x  max_pole*fliplr(unit_x)]', ...
                [min_pole*unit_y  max_pole*fliplr(unit_y)]', ...
                'y');
     else
         h=fill([min_pole*unit_x  mx mx -mx -mx mx mx]', ...
                [min_pole*unit_y  0 -mx -mx mx mx 0]', ...
                'y');
     end
     hold on
     text(ROC,-.25*MaxAbs,'ROC') % Label the ROC
 end


plot(cos(w),sin(w),'k.'); % plot Unit Circle
axis([-mx mx -mx mx]);
hold on
plot([0 0],[-mx mx],'k');
plot([-mx mx],[0 0],'k');
axis('equal')
axis('image');
ylabel('Im');
xlabel('Re');
title('Discrete pole/zero plot')
plot(real(ps),imag(ps),'x','markersize',12,'linewidth',2);
plot(real(zs),imag(zs),'o','markersize',12,'linewidth',2);
numz=sum(abs(zs)==0);
nump=sum(abs(ps)==0);
if numz>1,
    text(-0.1,-0.1,num2str(numz));
elseif nump>1,
    text(-0.1,-0.1,num2str(nump));
end
hold off
figure(gcf);

if nargout>0,
    ps_out=ps;
    zs_out=zs;
end