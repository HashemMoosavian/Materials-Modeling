%% Analysis Of 2 Dimension Truss
% if you have no support R1=0
% if you have pined support R1=1
% if you have inclined roller support R1=2
clc
clear 
close all
format long
fid=fopen('dumpperfect1.xyz');
fgetl(fid);
fgetl(fid);
fgetl(fid);nu=fscanf(fid,'%g',[1,inf]);
fgetl(fid);
er=fscanf(fid,'%g',[2,inf]);
fgetl(fid);
R=fscanf(fid,'%g',4*[1,inf]);
fclose(fid)
nond=size(R,2);






