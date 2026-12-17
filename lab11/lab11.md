# Lab 11


S = ATTCGAATCCATTAG

  A T G C
  
A 1 3 1 0
  
T 1 2 0 2
  
G 1 0 0 0
  
C 1 0 1 1



  A T G C
  
A x x x x
  
T x x x x
  
G x x x x
  
C x x x x
  
  1                                                   A  B
A->B            Is this a socastic machine? no     A  0  1
                                                   B  0  0


 1
 ->                                                  A  B
A  B            Is this a socastic machine? no    A  0  1
 <-                                               B  1  0
 1
                                                                         A
 1                                                                       ^
 ->  0.5                                             A     B             |
A  B -> B       Is this a socastic machine? yes   A  0     1             A        -->      B
 <-                                               B  0.5  0.5              \              /
 0.5                                                                            <=>C<=>

                                                                             A
      0.5                                                                    B
0.5   ->  0.5                                       A   B                    C
A <- A  B -> B  Is this a socastic machine? yes  A 0.5 0.5
      <-                                         B 0.5 0.5
      0.5

   A   B    C    D
A 0.6 0.2  0.2   0
B  0  0.2  0.8   0  
C 0.5  0    0   0.5  = V
D 0.5 0.5   0    0

A(1 0 0 0) X V = (0.6 0.2 0.2 0)
(0.6 0.2 0.2 0) X V = (0.466 0.174 0.22 0.14)
(0.466 0.174 0.22 0.14) X V = (0.4596 0.198 0.2324 0.11)
(0.4596 0.198 0.2324 0.11) X V = (0.447 0.1865 0.2503 0.1162)
(0.447 0.1865 0.2503 0.1162) x V = (0.4514 0.1848 0.2386 0.1252)


Let's make a chart with step 1 step 2 .... 6th step


xOy chart

y is measured in %
x 1 2 3 4 5 6 
plot a trend of each component
We expect a covergence but this not happens all the time. Sometimes it's an oscillation lim -> inf 


   A   B    C    D
A  1   3    1    0
B  1   2    0    2  
C  1   0    0    0  = V
D  1   0    1    1



    A     B      C      D
A  1/5   1/5    1/5     0
B  1/5   2/5     0     2/5 
C  1/5    0      0      0  = V
D  1/3    0     1/3    1/3


    A     B      C      D
A  1/5   1/5    1/5     0
B  1/5   2/5     0     2/5 
C  1/5    0      0      0  but with computations like 1/5 -> 0.2
D  1/3    0     1/3    1/3



P    = Nij/Sum _Nij
 i i

 




 S = ATGCTATGGABBBBB

N A T C G B
A 0 2 0 0 1
T 1 0 0 1 0
C 0 1 0 0 0
G 1 0 1 1 0 
B 0 0 0 0 4


P A T C G B
A 0 0.66 0 0 0.33
T 0.5 0 0 0.5 0      = P
C 0 1 0 0 0
G 0.33 0 0.33 0.33 0 
B 0 0 0 0 1


Facem starile 


A T C G B with arrows

A -> T 0.66
T -> A 0.5
A -> B 0.5
B -> B 1
T -> G 0.5
A -> G 0.33
G -> G 0.33
G -> C 0.33
C -> T 1


A T C G B
1 0 0 0 0 X P = (0 0,66 0 0 0.33)
(0 0,66 0 0 0.33) X P = (0.2222 0 0.444 0 0.3333)
(0.2222 0 0.444 0 0.3333) X P = (0.1481 0.1481 0.1481 0.1481 0.4074)
(0.1481 0.1481 0.1481 0.1481 0.4074) X P = do it 10 times

IF WE HAVE 1 ON THE DIAGONAL WHEN WE HAVE TO INFINITY IT WILL GET STUCK IN B!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! this is a general rule. IT'S A TRAP!