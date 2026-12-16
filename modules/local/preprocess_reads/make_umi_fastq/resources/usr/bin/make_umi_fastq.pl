#!/usr/bin/env perl

## make UMI-style single-end fastq file from STARsolo output (any droplet/bead platform).
## CPUS (environment) is the number of threads used for decompression
## CB_START, CB_LEN, UMI_START, UMI_LEN (environment, 1-based like STARsolo) override the barcode geometry;
## otherwise it is read from STARsolo Log.out, and if that fails it is guessed from the barcode read length (10x only)
## multi-part cell barcodes (CB_UMI_Complex, e.g. inDrop) are joined with '-' in the read name: <read>_<CB1-CB2>_<UMI>

use strict;
use warnings;

if (scalar @ARGV != 2) {
	print STDERR "USAGE: [CB_START=n CB_LEN=n UMI_START=n UMI_LEN=n] ./make_umi_fastq.pl <STARsolo directory> <output file>\n";
	exit 1;
}

my $dir = shift @ARGV;
my $out = shift @ARGV;
my $cpus = $ENV{'CPUS'} // 1;

## adapter used by CB_UMI_Complex anchors 2 (adapter start) and 3 (adapter end); N in the adapter matches any base
my ($adapter,$adapter_mm) = ('',1);
my @adapter_n_pos = ();

open OUT,">",$out or die "$!";

if (-s $dir."/Log.final.out") {
	print STDOUT "make_umi_fastq.pl: single cell sample is provided in the form of STARsolo output! Making a single-end, UMI-tools-formatted fastq file..\n";

	## we need to check if the file was mapped as paired-end; this changes what R1 and R2 actually are.
	## if $paired == 1, mate1 contains the barcode + UMI; if $paired == 0, it's mate2.
	my $paired = 0;
	my %solo;
	open LOG,"<",$dir."/Log.out" or die "$!";
	while (<LOG>) {
		$paired = 1 if (m/clip5pNbases 39 0/);
		if (m/^(solo(?:Type|CBstart|CBlen|UMIstart|UMIlen|CBposition|UMIposition|BarcodeMate|AdapterSequence|AdapterMismatchesNmax))\s+(.*?)\s*(~RE-DEFINED.*)?$/) {
			$solo{$1} = $2;
		}
	}
	close LOG;
	$paired = 1 if (defined $solo{'soloBarcodeMate'} && $solo{'soloBarcodeMate'} eq '1');
	if ($paired) {
		print STDOUT "make_umi_fastq.pl: sample was determined to be a paired-end experiment with the barcode in mate 1 (e.g. 10x 5')!\n";
	} else {
		print STDOUT "make_umi_fastq.pl: sample was determined to be a single-end experiment with a separate barcode read!\n";
	}

	## now do the processing. We keep only the BC+UMI part of the barcode read
	## this would lose some biological info in case of PE 5' experiments, but I think it should not matter this much for bacterial reads
	my ($R1,$R2) = ('') x 2;
	if (-e $dir."/Unmapped.out.mate1.gz" && -e $dir."/Unmapped.out.mate2.gz") {
		$R1 = ($paired) ? $dir."/Unmapped.out.mate1.gz" : $dir."/Unmapped.out.mate2.gz";
		$R2 = ($paired) ? $dir."/Unmapped.out.mate2.gz" : $dir."/Unmapped.out.mate1.gz";
	} elsif (-e $dir."/Unmapped.out.mate1.bz2" && -e $dir."/Unmapped.out.mate2.bz2") {
		$R1 = ($paired) ? $dir."/Unmapped.out.mate1.bz2" : $dir."/Unmapped.out.mate2.bz2";
		$R2 = ($paired) ? $dir."/Unmapped.out.mate2.bz2" : $dir."/Unmapped.out.mate1.bz2";
	} elsif (-e $dir."/Unmapped.out.mate1" && -e $dir."/Unmapped.out.mate2") {
		$R1 = ($paired) ? $dir."/Unmapped.out.mate1" : $dir."/Unmapped.out.mate2";
		$R2 = ($paired) ? $dir."/Unmapped.out.mate2" : $dir."/Unmapped.out.mate1";
	} else {
		print STDERR "make_umi_fastq.pl: cannot find unmapped read files Unmapped.out.mate(1/2) in the STARsolo directory! Exiting ..";
		exit 1;
	}

    print STDOUT "make_umi_fastq.pl: using the following input files:\n\tR1 = $R1\n\tR2 = $R2\n";
    my $star_log = $dir."/Log.final.out";
    my $total_reads = `grep "Number of input reads" $star_log | awk '{print \$6}' | tr -d '\n'`;
    my $total_unmapped = `grep "Number of reads unmapped" $star_log | awk -F "|" '{print \$2}' | awk '{sum+=\$1} END {print sum}' | tr -d '\n'`;
    print STDOUT "make_umi_fastq.pl: using STARsolo input: $total_reads total reads, $total_unmapped reads not mapped to host genome..\n";

	## the most common barcode read length is used for the 10x fallback and to sanity-check the geometry
	my %len_counts;
	my $sampled = 0;
	open SAMPLE,decompress_cmd($R1)." |" or die "$!";
	while (<SAMPLE>) {
		$sampled++;
		if ($sampled % 4 == 2) {
			chomp;
			$len_counts{length $_}++;
		}
		last if ($sampled >= 400000);
	}
	close SAMPLE;
	my ($bc_read_len) = sort { $len_counts{$b} <=> $len_counts{$a} || $b <=> $a } keys %len_counts;
	$bc_read_len //= 0;

	## barcode/UMI geometry is fixed per sample, so that every read gets a UMI of the same length (UMI-tools requires this).
	## each part is [startAnchor, startPos, endAnchor, endPos] as in STARsolo soloCBposition (0-based, inclusive)
	my ($cb_parts,$umi_parts,$source) = resolve_geometry(\%solo,$bc_read_len);
	my $need_adapter = grep { $_->[0] >= 2 || $_->[2] >= 2 } @$cb_parts, @$umi_parts;
	if ($need_adapter) {
		$adapter = uc($solo{'soloAdapterSequence'} // '-');
		$adapter_mm = $solo{'soloAdapterMismatchesNmax'} // 1;
		if ($adapter eq '-' || $adapter eq '') {
			print STDERR "make_umi_fastq.pl: ERROR - barcode positions are anchored to an adapter, but there is no soloAdapterSequence in Log.out! Exiting ..\n";
			exit 1;
		}
		@adapter_n_pos = grep { substr($adapter,$_,1) eq 'N' } 0 .. length($adapter) - 1;
		print STDOUT "make_umi_fastq.pl: looking for adapter $adapter with up to $adapter_mm mismatches..\n";
	}
	my $start_anchored = ! grep { $_->[0] != 0 || $_->[2] != 0 } @$cb_parts, @$umi_parts;
	my $min_len = 0;
	if ($start_anchored) {
		foreach my $p (@$cb_parts, @$umi_parts) {
			$min_len = $p->[3] + 1 if ($p->[3] + 1 > $min_len);
		}
	}
	my $umi_len = 0;
	$umi_len += $_->[3] - $_->[1] + 1 foreach (@$umi_parts);
	printf STDOUT "make_umi_fastq.pl: barcode geometry from %s: CB %s, UMI %s (STARsolo anchor_start_anchor_end notation); most common barcode read length is %d..\n",
		$source, join(" ",map { join "_",@$_ } @$cb_parts), join(" ",map { join "_",@$_ } @$umi_parts), $bc_read_len;
	print STDERR "make_umi_fastq.pl: WARNING - most common barcode read length ($bc_read_len) is shorter than the barcode geometry needs ($min_len)! Most reads will be discarded.\n" if ($start_anchored && $bc_read_len > 0 && $bc_read_len < $min_len);
	print STDERR "make_umi_fastq.pl: WARNING - UMI length is $umi_len, not 10 or 12; fine for non-10x platforms, check the geometry otherwise.\n" if ($umi_len != 10 && $umi_len != 12);

    ## this occasionally stupid concoction reads 2 fastq files synchronously.
	open READ1,decompress_cmd($R1)." |" or die "$!";
	open READ2,decompress_cmd($R2)." |" or die "$!";

	my $nr = 1;
	my ($rname,$bc,$umi,$seq,$qual,$status) = ('') x 6;
	my ($passed,$discarded,$truncated,$no_adapter) = (0) x 4;

	while (<READ1>) {
		my $r1 = $_;
		chomp $r1;
		my $r2 = <READ2>;
		chomp $r2;

		if ($nr % 4 == 1) {
            ## we take take the read name before any space; also, R1/R2 names should match, but if they don't, we use R1
            $rname = (split /\s/,$r1)[0];
            my $rname2 = (split /\s/,$r2)[0];
		    print STDERR "make_umi_fastq.pl: WARNING - read names do not match: $rname =/= $rname2!\n" if ($rname ne $rname2);
		} elsif ($nr % 4 == 2) {
		    my $adapter_pos = ($need_adapter) ? find_adapter($r1) : undef;
		    if ($need_adapter && ! defined $adapter_pos) {
		        $status = 'no_adapter';
		    } else {
		        my $cbs = extract_parts($r1,$cb_parts,$adapter_pos);
		        my $umis = extract_parts($r1,$umi_parts,$adapter_pos);
		        if (defined $cbs && defined $umis) {
		            $bc = join "-",@$cbs;
		            $umi = join "",@$umis;
		            $status = 'ok';
		        } else {
		            $status = 'short';
		        }
		    }
		    $seq = $r2;
		} elsif ($nr % 4 == 0) {
		    $qual = $r2;
		    if ($status eq 'no_adapter') {
		        $no_adapter++;
		    } elsif ($status eq 'short') {
		        $truncated++;
		    } elsif (! low_complexity($seq)) {
		        printf OUT "%s_%s_%s\n%s\n+\n%s\n",$rname,$bc,$umi,$seq,$qual;
		        $passed++;
		    } else {
		        $discarded++;
		    }
		}
		$nr++;
	}
	close READ1;
	close READ2;
	print STDOUT "make_umi_fastq.pl: making UMI-tools formatted reads: outputted $passed reads, discarded $discarded reads as low-complexity sequences, $truncated reads with a barcode read too short for the barcode geometry and $no_adapter reads without the adapter..\n";
} else {
	print STDERR "make_umi_fastq.pl: ERROR - $dir/Log.final.out is missing; only STARsolo output directories are supported! Exiting .. \n";
	exit 1;
}

close OUT;

sub decompress_cmd {
    my $file = shift @_;
    return "pigz -p$cpus -cd $file" if ($file =~ m/gz$/);
    return "pbzip2 -p$cpus -cd $file" if ($file =~ m/bz2$/);
    return "cat $file";
}

sub simple_part {
    my ($start,$len) = @_;
    return [0,$start,0,$start + $len - 1];
}

sub resolve_geometry {
    my ($solo,$bc_read_len) = @_;
    my @override = map { $ENV{$_} } qw(CB_START CB_LEN UMI_START UMI_LEN);
    my $n_set = grep { defined $_ && $_ ne '' } @override;
    if ($n_set == 4) {
        return ([simple_part($override[0]-1,$override[1])],[simple_part($override[2]-1,$override[3])],"samplesheet");
    } elsif ($n_set > 0) {
        print STDERR "make_umi_fastq.pl: ERROR - cb_start, cb_len, umi_start and umi_len must be given together! Exiting ..\n";
        exit 1;
    }

    my $type = $solo->{'soloType'} // 'None';
    if ($type eq 'CB_UMI_Simple' || $type eq 'Droplet') {
        my $cb_start = $solo->{'soloCBstart'} // 1;
        my $cb_len = $solo->{'soloCBlen'} // 16;
        my $umi_start = $solo->{'soloUMIstart'} // 17;
        my $umi_len = $solo->{'soloUMIlen'} // 10;
        return ([simple_part($cb_start-1,$cb_len)],[simple_part($umi_start-1,$umi_len)],"STARsolo Log.out ($type)");
    } elsif ($type eq 'CB_UMI_Complex') {
        my $cb = parse_positions($solo->{'soloCBposition'},'soloCBposition');
        my $umi = parse_positions($solo->{'soloUMIposition'},'soloUMIposition');
        foreach my $p (@$umi) {
            if ($p->[0] != $p->[2]) {
                print STDERR "make_umi_fastq.pl: ERROR - soloUMIposition ".join("_",@$p)." has different start and end anchors, so the UMI length would vary! Exiting ..\n";
                exit 1;
            }
        }
        return ($cb,$umi,"STARsolo Log.out ($type)");
    }

    print STDERR "make_umi_fastq.pl: WARNING - STARsolo soloType '$type' gives no barcode geometry; guessing 10x geometry from the barcode read length..\n";
    my $bclen = ($bc_read_len > 24) ? 16 : 14;
    my $umilen = ($bc_read_len > 28) ? 10 : $bc_read_len - $bclen;         ## it's 10 for 5' PE, 10 for 3' v1(24-14) or v2(26-16), and 12 for 3'v3 (28-16)
    return ([simple_part(0,$bclen)],[simple_part($bclen,$umilen)],"barcode read length (10x guess)");
}

sub parse_positions {
    ## STARsolo positions are startAnchor_startPos_endAnchor_endPos, 0-based and inclusive;
    ## anchors: 0 = read start, 1 = read end, 2 = adapter start, 3 = adapter end
    my ($value,$name) = @_;
    if (! defined $value || $value eq '-') {
        print STDERR "make_umi_fastq.pl: ERROR - CB_UMI_Complex sample has no $name in Log.out! Exiting ..\n";
        exit 1;
    }
    my @parts;
    foreach my $pos (split /\s+/,$value) {
        my @p = split /_/,$pos;
        my $valid = (scalar @p == 4 && ! grep { ! m/^-?\d+$/ } @p);
        $valid = 0 if ($valid && ($p[0] !~ m/^[0-3]$/ || $p[2] !~ m/^[0-3]$/));
        if (! $valid) {
            print STDERR "make_umi_fastq.pl: ERROR - cannot parse $name '$pos'! Exiting ..\n";
            exit 1;
        }
        push @parts, \@p;
    }
    return \@parts;
}

sub find_adapter {
    ## best (fewest mismatches, then leftmost) ungapped match of the adapter; returns [start, end] or undef
    my $read = shift @_;
    my $alen = length $adapter;
    if (! @adapter_n_pos) {
        my $i = index $read,$adapter;
        return [$i,$i + $alen - 1] if ($i >= 0);
    }
    my ($best,$best_mm) = (undef,$adapter_mm + 1);
    for (my $o = 0; $o + $alen <= length $read; $o++) {
        my $sub = substr $read,$o,$alen;
        substr($sub,$_,1) = 'N' foreach (@adapter_n_pos);
        my $mm = ($sub ^ $adapter) =~ tr/\0//c;
        if ($mm < $best_mm) {
            ($best,$best_mm) = ($o,$mm);
            last if ($mm == 0);
        }
    }
    return (defined $best) ? [$best,$best + $alen - 1] : undef;
}

sub anchor_base {
    my ($anchor,$read_len,$adapter_pos) = @_;
    return 0 if ($anchor == 0);
    return $read_len - 1 if ($anchor == 1);
    return $adapter_pos->[0] if ($anchor == 2);
    return $adapter_pos->[1];
}

sub extract_parts {
    ## returns the sequences of all parts, or undef if any part falls outside the read
    my ($read,$parts,$adapter_pos) = @_;
    my $len = length $read;
    my @seqs;
    foreach my $p (@$parts) {
        my $s = anchor_base($p->[0],$len,$adapter_pos) + $p->[1];
        my $e = anchor_base($p->[2],$len,$adapter_pos) + $p->[3];
        return undef if ($s < 0 || $e >= $len || $e < $s);
        push @seqs, substr($read,$s,$e - $s + 1);
    }
    return \@seqs;
}

sub low_complexity {
    my $low_comp = 0;
    ## identify low complexity sequences of few kinds:
    ## (1) over 80% (changed from 90% because of empiric evidence!) of the same letter overall;
    ## (2) a run spanning 60%+ of the read of the most frequent letter with 1 mismatch allowed
    my $str = shift @_;
    chomp $str;
    my $C = {};
    ## find the most common letter in the string
    my $top_ltr;
    my $top_count = 0;
    my @ltrs = split //,$str;
    foreach my $ltr (@ltrs) {
        if (! defined $C->{$ltr}) {
            $C->{$ltr} = 1;
	    } else {
	        $C->{$ltr}++;
	    }
        if (! defined $top_ltr) {
	        $top_ltr = $ltr;
	        $top_count = 1;
	    } elsif ($C->{$ltr} >= $top_count) {
	        $top_ltr = $ltr;
	        $top_count = $C->{$ltr};
	    }
    }

    ## now calculate fraction of the top letter & set low_comp to 1 if it's 80%+
    my $str_len = length $str;
    $low_comp = 1 if ($top_count/$str_len >= 0.8);

    ## find longest substring of $top_ltr, allowing for 1 mismatch
    my $mismatch = 0;
    my $max_substr = 0;
    my $cur_substr = 0;
    foreach my $ltr (@ltrs) {
        if ($ltr eq $top_ltr) {
            $cur_substr++;
            $max_substr = ($cur_substr > $max_substr) ? $cur_substr : $max_substr;
        } elsif ($ltr ne $top_ltr && $cur_substr == 0) {
	        next; ## don't count mismatches if we are not in the homopolymer yet
        } elsif ($ltr ne $top_ltr && $mismatch == 0) {
	        $mismatch = 1;
	        $cur_substr++;
	        $max_substr = ($cur_substr > $max_substr) ? $cur_substr : $max_substr;
	    } elsif ($ltr ne $top_ltr && $mismatch == 1) {
	        $mismatch = 0;
	    $cur_substr = 0;
        }
    }
    $low_comp = 1 if ($max_substr/$str_len >= 0.6);
    return $low_comp;
}
