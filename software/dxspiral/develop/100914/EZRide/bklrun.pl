#!/usr/bin/perl -w

(($N=(($task,$ic,$fc)=@ARGV))==3) or 
(($N=(($task,$fc)=@ARGV))==2) or die "two or three args not $N please";

# This version: do all work in the subsidrectory eponymous to the final conditions file 

$stem=$fc;
$stem=~s/\.[^\.]*$//;

-e $stem or mkdir $stem;
-d $stem or die;
(0==system "cp $task $stem/task_bark.dat") or die;
if ($N==3) { 
  (0==system "cp $ic $stem/ic.dat") or die;
  -e $ic."gm" and system "cp ".$ic."gm $stem/gmic.dat";
  -e $ic."rf" and system "cp ".$ic."rf $stem/rfic.dat";
} else {
  unlink "$stem/ic.dat"; # in case it was already there
}
chdir $stem or die; 

system "rm *.png";

(0==system "bklride") or die;

chdir "..";
(0==system "ln -s $stem/fc.dat $fc") or die;
system "ln -s $stem/gmfc.dat $fc"."gm";
system "ln -s $stem/rffc.dat $fc"."rf";

