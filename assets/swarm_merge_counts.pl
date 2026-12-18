#!/usr/bin/perl -w
use strict;
use Getopt::Std;
use List::MoreUtils qw(uniq);


# - - - - - H E A D E R - - - - - - - - - - - - - - - - -
#Goals of script:
#Import ASVs_counts.tsv and swarm output (-o).
#Output ASV table merged on swarm representatives.

# - - - - - C O M M A N D    L I N E    O P T I O N S - - - - - - - -
my %options=();
getopts("a:s:", \%options);

die "Usage: $0 -a ASVs_counts.tsv -s swarm_ASV_map.txt\n"
    unless ($options{a} && $options{s});

# - - - - - G L O B A L  V A R I A B L E S  - - - - - -
my %ASV;
my %SWARM;
my %NEW_ASV;
my @samples;

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# - - - - - M A I N - - - - - - - - - - - - - - - - - - - -
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#IMPORT ASV count table info
open(IN1, "<$options{a}") or die "\n\nThere is no $options{a} file!!\n\n";
my @asv_dat = <IN1>; close(IN1);
my $sample_header = shift(@asv_dat); chomp($sample_header);
@samples = split('\t', $sample_header);
foreach my $line (@asv_dat)
	{	chomp($line);
		my @data = split('\t', $line);
		my $asv = $data[0]; chomp($asv);
		foreach my $i (1..$#data)
			{	my $number = $data[$i]; chomp($number);
                my $samplehead = $samples[$i]; chomp($samplehead);
				$ASV{$asv}{$samplehead} = $number; #Stores ASV count by sample
			}
	}
    
#IMPORT swarm output table
open(IN2, "<$options{s}") or die "\n\nThere is no $options{s} file!!\n\n";
my @swarm_dat = <IN2>; close(IN2);
foreach my $line (@swarm_dat)
    {   chomp($line);
        my @data = split(' ', $line);
        my $repasv = $data[0];
        my $string = join(';', @data);
        $SWARM{$repasv} = $string;
    }

#Collapse ASV counts on swarm clusters
foreach my $i (sort keys %SWARM)
    {   my $asvscountstring = $SWARM{$i};
        my @asvs_to_count = split(';',$asvscountstring);
        foreach my $j (1..$#samples)
            {   my $samplename = $samples[$j]; chomp($samplename);
                foreach my $k (@asvs_to_count)
                    {   $NEW_ASV{$i}{$samplename} += $ASV{$k}{$samplename}
                    }
            }
    }

#Print out new ASV table
print "x";
foreach my $i (1..$#samples)
    {   my $sample = $samples[$i];
        chomp($sample);
        print "\t$sample";
    }
print "\n";
foreach my $i (sort {
    my ($anum) = $a =~ /ASV_(\d+)/;
    my ($bnum) = $b =~ /ASV_(\d+)/;
    $anum <=> $bnum;
} keys %NEW_ASV)
    {   print "$i";
        foreach my $k (1..$#samples)
            {   my $sample = $samples[$k];
                chomp($sample);
                print "\t$NEW_ASV{$i}{$sample}";
            }
        print "\n";
    }

    