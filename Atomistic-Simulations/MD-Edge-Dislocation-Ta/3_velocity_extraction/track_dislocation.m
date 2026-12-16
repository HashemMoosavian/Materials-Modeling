%% Analysis Of 2 Dimension Truss
% if you have no support R1=0
% if you have pined support R1=1
% if you have inclined roller support R1=2
clc
clear 
close all
format long
fid=fopen('dumpperfect1.xyz');
k=0;thermo=10;
notim=2000;
E0=zeros(notim,1);

fgetl(fid);
fgetl(fid);
fgetl(fid);nu=fscanf(fid,'%g',[1,inf]);
fclose(fid);
T1(:).a=zeros(5,nu);
Fr=zeros(nu*notim,3);
fid=fopen('dumpperfect1.xyz');
for i=1:notim
fgetl(fid);
E0(i,1)=fscanf(fid,'%g',[1,inf]);
fgetl(fid);nu=fscanf(fid,'%g',[1,inf]);
fgetl(fid);fgetl(fid);fgetl(fid);fgetl(fid);fgetl(fid);
R=fscanf(fid,'%g',5*[1,inf]);
nond=size(R,2);
T1(i).a=R;
end
fclose(fid);
for i=1:notim

    for j=1:nond
         if T1(i).a(5,j)>4.0&&T1(i).a(5,j)<6.0&&T1(i).a(3,j)<1&&T1(i).a(3,j)>-1
%              if T1(i).a(5,j)>7
            k=k+1;
            Fr(k,1)=T1(i).a(2,j);
            Fr(k,2)=T1(i).a(3,j);
            Fr(k,3)=E0(i);
        end
    end
end
Fr(k+1:nond*notim,:)=[];
nocdf=size(Fr,1);

ss=10;r10=200;
[tt,xx,yhat,P1]=PLOT(r10,ss,nocdf,E0,Fr);
plot(tt,xx,'o')%,tt,yhat,'r-');
% 
% [y,x]=PLOT2(nocdf,E0,Fr);
% plot (x,y,'o');

