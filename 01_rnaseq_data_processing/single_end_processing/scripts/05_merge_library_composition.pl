#!/usr/bin/env perl
# Purpose: aggregate the per-sample feature-tag count lists produced by
#   04_tagbam_library_composition.sh into a single Feature x Sample table,
#   appending each sample's total mapped-read count (Z:TOTAL) from
#   samtools flagstat. This is a library-composition QC summary, not
#   annotation preparation and not the count matrix used for DESeq2.
# Inputs:  <TAGGED_LIST_DIR>/<SAMPLE>.tagged.list, <BAM_BASE_DIR>/<SAMPLE>/<SAMPLE>.sorted.bam
# Outputs: merged Feature x Sample table printed to stdout
# Dependencies: samtools
# Usage: perl 05_merge_library_composition.pl <TAGGED_LIST_DIR> <BAM_BASE_DIR> > merged_features.tsv
use strict;
use warnings;

my %hash = ();
my %libs = ();
my $SAMTOOLS = $ENV{SAMTOOLS} // "/home/private/packages/samtools-1.6/samtools";

my $path     = $ARGV[0] // '';
my $bam_base = $ARGV[1] // '';

die "Usage: perl $0 <TAGGED_LIST_DIR> <BAM_BASE_DIR>\n" unless (-d $path && -d $bam_base);

opendir(my $dh, $path) or die "cannot open directory: $path\n";
my @docs = grep(/tagged\.list$/, readdir($dh));
closedir($dh);

foreach my $file (@docs) {
    my $full_list = "$path/$file";

    my ($entry, $rest) = split(/_vs_/, $file, 2);
    $entry //= $file;
    $entry =~ s/\.tagged\.list$//;

    $libs{$entry} = 1;
    open(my $in, '<', $full_list) or die "cannot open $full_list\n";
    while (my $line = <$in>) {
        chomp($line);
        $line =~ s/^\s+//g;
        next if $line eq '';

        my ($num, $feature) = split(/\s+/, $line, 2);
        next unless defined $num && defined $feature;

        if ($feature =~ /\;/) {
            if ($feature =~ /YB\:Z\:3pUTR\;5pUTR/) { next; }
            elsif ($feature =~ /sno/)    { $hash{"YB:Z:sno"}{$entry}    += $num; }
            elsif ($feature =~ /tRNA/)   { $hash{"YB:Z:tRNA"}{$entry}   += $num; }
            elsif ($feature =~ /UsnRNA/) { $hash{"YB:Z:UsnRNA"}{$entry} += $num; }
            elsif ($feature =~ /rRNA/)   { $hash{"YB:Z:rRNA"}{$entry}   += $num; }
            elsif ($feature =~ /misc/)   { $hash{"YB:Z:misc"}{$entry}   += $num; }
            elsif ($feature =~ /cds/)    { $hash{"YB:Z:cds"}{$entry}    += $num; }
            elsif ($feature =~ /TBsRNA/ || $feature =~ /other_sRNA/) {
                $hash{"YB:Z:TBsRNA"}{$entry} += $num;
            } else {
                print STDERR "Unclassified multi-feature: $feature\n";
            }
        } else {
            $hash{$feature}{$entry} = $num;
        }
    }
    close($in);

    # BAM path convention: <BAM_BASE_DIR>/<SAMPLE>/<SAMPLE>.sorted.bam
    my $bam = "$bam_base/$entry/$entry.sorted.bam";

    if (!-f $bam) {
        print STDERR "WARNING: BAM not found for $entry: $bam\n";
        next;
    }

    # Single-end: take total reads from the first line of samtools flagstat,
    # e.g. "12345678 + 0 in total (QC-passed reads + QC-failed reads)"
    open(my $bamfh, "$SAMTOOLS flagstat '$bam' |") or die "cannot run samtools flagstat on $bam\n";
    my $total;
    while (my $l = <$bamfh>) {
        chomp($l);
        if ($l =~ /^(\d+)\s+\+\s+\d+\s+in\s+total/) {
            $total = $1;
            last;
        }
    }
    close($bamfh);

    if (defined $total) {
        $hash{'Z:TOTAL'}{$entry} = $total;
    } else {
        print STDERR "WARNING: could not parse TOTAL from flagstat for $entry ($bam)\n";
    }
}

my @all_libs = sort keys %libs;
print "Feature\t", join("\t", @all_libs), "\n";

foreach my $f (sort keys %hash) {
    print $f;
    foreach my $lib (@all_libs) {
        my $v = defined $hash{$f}{$lib} ? $hash{$f}{$lib} : 0;
        print "\t", $v;
    }
    print "\n";
}
