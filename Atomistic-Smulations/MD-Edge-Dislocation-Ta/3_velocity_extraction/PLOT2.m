function [y,x]=PLOT2(nocdf,E0,Fr)
    x=zeros(nocdf,1);
    y=zeros(nocdf,1);
    p=0;
    for i=1:nocdf
        if Fr(i,3)==E0(30)
            p=p+1;
            x(p)=Fr(i,1);
            y(p)=Fr(i,2);
        end
    end
x(p+1:nocdf)=[];
y(p+1:nocdf)=[];    


