# Test 2 KM

Make new directories for test 2, raw data, and analyses  
/lustre/isaac24/proj/UTK0505/kmcnutt6
```
mkdir mytest2
cd mytest2
mkdir analyses
mkdir raw 
```
Make symbolic link for raw data 
```
cd raw 
ln -s /lustre/isaac24/proj/UTK0505/test2/reads /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/raw
```


