function [tt,xx,yhat,P1]=PLOT(r10,ss,nocdf,E0,Fr)

r10=r10*ss;
xx=zeros(1,r10);
tt=zeros(1,r10);
for j=1:r10/ss
    x=zeros(nocdf,1);
    y=zeros(nocdf,1);
    p=0;
    for i=1:nocdf
        if Fr(i,3)==E0(ss*j)
            p=p+1;
            x(p)=Fr(i,1);
            y(p)=Fr(i,2);
        end
    end
x(p+1:nocdf)=[];
y(p+1:nocdf)=[];    
% plot (x,y,'o');
xx(j)=sum(x)/size(x,1);
tt(j)=E0(ss*j,1)*.001;
end
xx(r10/ss+1:r10)=[];
tt(r10/ss+1:r10)=[];
E0=E0';
%  plot (tt,xx,'o');
 P1 = polyfit(tt,xx,1) ;
yhat = polyval(P1,tt);
