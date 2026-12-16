for a in 3.3 3.4 3.5 3.6 3.7
do
echo "a= $a"   

cat >POSCAR <<!
cubic diamond
 $a 
 0.5 0.5 0.0
 0.0 0.5 0.5
 0.5 0.0 0.5
 2
direct
 0.0 0.0 0.0
 0.25 0.25 0.25
!

vasp


E=`tail -1 OSZICAR`
echo $a $E >>SUMMARY

done


