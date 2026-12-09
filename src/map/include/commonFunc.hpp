/**
 * @file    commonFunc.hpp
 * @author  Chirag Jain <cjain7@gatech.edu>
 */

#ifndef COMMON_FUNC_HPP
#define COMMON_FUNC_HPP

#include <vector>
#include <map>
#include <algorithm>
#include <deque>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>

//Own includes
#include "map/include/map_parameters.hpp"

//External includes
#include "common/murmur3.h"
#include "common/prettyprint.hpp"
#include "common/ankerl/unordered_dense.hpp"
#include "map/include/streamingMinHash.hpp"

#include "assert.h"
#include <cerrno>
#include <cstring>
#include <iostream>

namespace skch {
    /**
     * @namespace skch::CommonFunc
     * @brief     Implements frequently used common functions
     */
    namespace CommonFunc {
        //seed for murmerhash
        const int seed = 42;

        /// Exit with status 1 if a write, flush or close on an output stream failed (e.g. ENOSPC, no space left on device)
        inline void checkOutput(const std::ostream& out, const std::string& path, const char* step) {
            if (!out.fail()) return;
            std::cerr << "[wfmash] Error: " << step << " failed for output " << path << ": " << std::strerror(errno) << std::endl;
            std::exit(1);
        }

        // Pivot to keep track of sketch border
        template <typename I>
        struct Pivot {
            I p;
            int64_t rank;
        };

        /*
New implementation of reverse complement

    Start 1: wfmash-time-LPA
1/6 Test #1: wfmash-time-LPA .......................................   Passed    8.10 sec
    Start 2: wfmash-subset-LPA-to-SAM
2/6 Test #2: wfmash-subset-LPA-to-SAM ..............................   Passed    1.44 sec
    Start 3: wfmash-mapping-coverage-with-8-yeast-genomes-to-PAF
3/6 Test #3: wfmash-mapping-coverage-with-8-yeast-genomes-to-PAF ...   Passed   27.42 sec

First round removing comparisons is a 25% speedup for yeast

Test project /export/local/home/wrk/iwrk/opensource/code/pangenome/wfmash/build
    Start 1: wfmash-time-LPA
1/6 Test #1: wfmash-time-LPA .......................................   Passed    8.03 sec
    Start 2: wfmash-subset-LPA-to-SAM
2/6 Test #2: wfmash-subset-LPA-to-SAM ..............................   Passed    1.36 sec
    Start 3: wfmash-mapping-coverage-with-8-yeast-genomes-to-PAF
3/6 Test #3: wfmash-mapping-coverage-with-8-yeast-genomes-to-PAF ...   Passed   21.98 sec

        */

        /**
         * @brief   reverse complement of kmer (borrowed from mash)
         * @note    assumes dest is pre-allocated
         *
         */
        inline void reverseComplement(const char *src, char *dest, int length) {
            constexpr unsigned char complement[] = "                                                                 TBGDEFCHIJKLMNOPQRSAUVWXYZ      tbgdefchijklmnopqrsauvwxyz";
            assert(complement[65]=='T');
            assert(complement[66]=='B');
            const int length1 = length-1;
            for (int i = 0; i < length; i++) {
                dest[length1-i] = complement[src[i]];
            }
            // returns dest. Note dest is not zero terminated.
        }

        inline void reverseComplementOld(const char *src, char *dest, int length) {
            for (int i = 0; i < length; i++) {
                char base = src[i];

                switch (base) {
                    case 'A':
                        base = 'T';
                        break;
                    case 'C':
                        base = 'G';
                        break;
                    case 'G':
                        base = 'C';
                        break;
                    case 'T':
                        base = 'A';
                        break;
                    default:
                        break;
                }

                dest[length - i - 1] = base;
            }
        }
        // Crazy hack char table to test for canonical bases
    constexpr int valid_dna[127] = {
        1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 0, 1, 0, 1, 1, 1,
        0, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 0, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1, 0, 1, 0, 1,
        1, 1, 0, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 0, 1, 1, 1, 1,
        1, 1, 1, 1, 1, 1
    };

    /**
     * @brief               convert DNA or AA alphabets to upper case, converting non-canonical DNA bases to N
     * @param[in]   seq     pointer to input sequence
     * @param[in]   len     length of input sequence
     */
        inline void makeUpperCaseAndValidDNA(char *seq, offset_t len) {
            for (int i = 0; i < len; i++) {
                if (seq[i] > 96 && seq[i] < 123) {
                    seq[i] -= 32;
                }

                if (valid_dna[seq[i]]) {
                    seq[i] = 'N';
                }
            }
        }

//        /**
//       * @brief               convert DNA or AA alphabets to upper case
//       * @param[in]   seq     pointer to input sequence
//       * @param[in]   len     length of input sequence
//       */
//        inline void makeUpperCase(char *seq, offset_t len) {
//            for (int i = 0; i < len; i++) {
//                if (seq[i] > 96 && seq[i] < 123) {
//                    seq[i] -= 32;
//                }
//            }
//        }
//
//        /**
//         * @brief               convert non-canonical DNA bases to N
//         * @param[in]   seq     pointer to input sequence
//         * @param[in]   len     length of input sequence
//         */
//        inline void makeValidDNA(char *seq, offset_t len) {
//            for (int i = 0; i < len; i++) {
//                if (rkmh::valid_dna[seq[i]]) {
//                    seq[i] = 'N';
//                }
//            }
//        }

        /**
         * @brief   hashing kmer string (borrowed from mash)
         */
        inline hash_t getHash(const char *seq, int length) {
            char data[16];
            MurmurHash3_x64_128(seq, length, seed, data);

            hash_t hash;

            hash = *((hash_t *) data);

            return hash;
        }

        /**
         * @brief		takes hash value of kmer and adjusts it based on kmer's weight
         *					this value will determine its order for minimizer selection
         * @details	this is inspired from Chum et al.'s min-Hash and tf-idf weighting
         */
//        static inline double applyWeight(char* kmer, int kmer_size, hash_t kmer_hash, const std::unordered_set<std::string>& high_freq_kmers) {
//            double x = kmer_hash * 1.0 / UINT32_MAX;  //bring it within [0, 1]
//            //assert (x >= 0.0 && x <= 1.0);
//
//            std::string kmer_str(kmer, kmer_size);
//            if (high_freq_kmers.count(kmer_str) > 0) {
//                /* downweigting by a factor of 8 */
//                /* further aggressive downweigting may affect accuracy */
//                double p2 = x*x;
//                double p4 = p2 * p2;
//                return - 1.0 * (p4 * p4);
//            }
//            return -1.0 * x;
//
//            //range of returned value is between [-1,0]
//            //we avoid adding one for better double precision
//        }


        /**
         * @brief       Compute the minimum s kmers for a string.
         * @param[out]  minmerIndex     container storing sketched Kmers
         * @param[in]   seq                 pointer to input sequence
         * @param[in]   len                 length of input sequence
         * @param[in]   kmerSize
         * @param[in]   s                   sketch size.
         * @param[in]   seqCounter          current sequence number, used while saving the position of minimizer
         */
        template <typename T>
          inline void sketchSequence(
              std::vector<T> &minmerIndex,
              char* seq,
              offset_t len,
              int kmerSize,
              int alphabetSize,
              int sketchSize,
              seqno_t seqCounter)
        {
          makeUpperCaseAndValidDNA(seq, len);

          //Compute reverse complement of seq
          std::unique_ptr<char[]> seqRev(new char[len]);
          //char* seqRev = new char[len];

          if(alphabetSize == 4) //not protein
            CommonFunc::reverseComplement(seq, seqRev.get(), len);

          // TODO cleanup
          ankerl::unordered_dense::map<hash_t, MinmerInfo> sketched_vals;
          std::vector<hash_t> sketched_heap;
          sketched_heap.reserve(sketchSize+1);

          // Get distance until last "N"
          int ambig_kmer_count = 0;
          for (int i = kmerSize - 1; i >= 0; i--)
          {
            if (seq[i] == 'N')
            {
                ambig_kmer_count = i+1;
                break;
            }
          }

          for(offset_t i = 0; i < len - kmerSize + 1; i++)
          {

            if (seq[i+kmerSize-1] == 'N')
            {
              ambig_kmer_count = kmerSize;
            }
            //Hash kmers
            hash_t hashFwd = CommonFunc::getHash(seq + i, kmerSize);
            hash_t hashBwd;

            if(alphabetSize == 4)
              hashBwd = CommonFunc::getHash(seqRev.get() + len - i - kmerSize, kmerSize);
            else  //proteins
              hashBwd = std::numeric_limits<hash_t>::max();   //Pick a dummy high value so that it is ignored later

            //Consider non-symmetric kmers only
            if(hashBwd != hashFwd && ambig_kmer_count == 0)
            {
              //Take minimum value of kmer and its reverse complement
              hash_t currentKmer = std::min(hashFwd, hashBwd);

              //Check the strand of this minimizer hash value
              auto currentStrand = hashFwd < hashBwd ? strnd::FWD : strnd::REV;

              if (sketched_heap.size() < sketchSize || currentKmer <= sketched_heap.front())
              {
                if (sketched_heap.empty() || sketched_vals.find(currentKmer) == sketched_vals.end())
                {

                  // Add current hash to heap
                  if (sketched_vals.size() < sketchSize || currentKmer < sketched_heap.front())
                  {
                      sketched_vals[currentKmer] = MinmerInfo{currentKmer, i, i, seqCounter, currentStrand};
                      sketched_heap.push_back(currentKmer);
                      std::push_heap(sketched_heap.begin(), sketched_heap.end());
                  }

                  // Remove one if too large
                  if (sketched_vals.size() > sketchSize)
                  {
                      sketched_vals.erase(sketched_heap[0]);
                      std::pop_heap(sketched_heap.begin(), sketched_heap.end());
                      sketched_heap.pop_back();
                  }
                }
                else
                {
                  // TODO these sketched values might never be useful, might save memory by deleting
                  // extend the length of the window
                  sketched_vals[currentKmer].wpos_end = i;
                  sketched_vals[currentKmer].strand += currentStrand == strnd::FWD ? 1 : -1;
                }
              }
            }
            if (ambig_kmer_count > 0)
            {
              ambig_kmer_count--;
            }
          }

          minmerIndex.resize(sketched_heap.size());
          for (auto rev_it = minmerIndex.rbegin(); rev_it != minmerIndex.rend(); rev_it++)
          {
            *rev_it = (std::move(sketched_vals[sketched_heap.front()]));
            (*rev_it).strand = (*rev_it).strand > 0 ? strnd::FWD : ((*rev_it).strand == 0 ? strnd::AMBIG : strnd::REV);

            std::pop_heap(sketched_heap.begin(), sketched_heap.end());
            sketched_heap.pop_back();
          }
          return;
        }

        /**
         * @brief       Compute sketch using efficient streaming MinHash
         * @param[out]  minmerIndex     container storing sketched Kmers
         * @param[in]   seq             pointer to input sequence
         * @param[in]   len             length of input sequence
         * @param[in]   kmerSize
         * @param[in]   alphabetSize
         * @param[in]   sketchSize      sketch size (number of minimizers)
         * @param[in]   windowSize      window size (for position tracking)
         * @param[in]   seqCounter      current sequence number
         * @param[in]   progress        progress meter
         */
        template <typename T>
        inline void sketchSequenceStreaming(
            std::vector<T> &minmerIndex,
            char* seq,
            offset_t len,
            int kmerSize,
            int alphabetSize,
            int sketchSize,
            int windowSize,
            seqno_t seqCounter,
            progress_meter::ProgressMeter* progress = nullptr)
        {
            makeUpperCaseAndValidDNA(seq, len);
            
            // Pure MinHash - sketch size is the number of minimum hashes we keep
            StreamingMinHash sketch(sketchSize, windowSize);
            
            // Buffer for reverse complement
            std::unique_ptr<char[]> seqRev(new char[kmerSize]);
            
            // Track ambiguous k-mers
            int ambig_kmer_count = 0;
            for (int i = kmerSize - 1; i >= 0; i--) {
                if (seq[i] == 'N') {
                    ambig_kmer_count = i + 1;
                    break;
                }
            }
            
            // Track first occurrence position for each hash
            std::unordered_map<hash_t, offset_t> hashFirstPos;
            
            // Process all k-mers and build MinHash sketch
            for (offset_t i = 0; i <= len - kmerSize; i++) {
                // Batch updates: one shared atomic per 2^20 k-mers
                if (progress && (i & 0xFFFFF) == 0xFFFFF) progress->increment(0x100000);
                
                // Check for N at the end of current k-mer
                if (seq[i + kmerSize - 1] == 'N') {
                    ambig_kmer_count = kmerSize;
                }
                
                if (ambig_kmer_count == 0) {
                    // Hash forward k-mer
                    hash_t hashFwd = CommonFunc::getHash(seq + i, kmerSize);
                    hash_t hashBwd = std::numeric_limits<hash_t>::max();
                    
                    // Hash reverse complement for DNA
                    if (alphabetSize == 4) {
                        CommonFunc::reverseComplement(seq + i, seqRev.get(), kmerSize);
                        hashBwd = CommonFunc::getHash(seqRev.get(), kmerSize);
                    }
                    
                    // Use canonical k-mer
                    if (hashFwd != hashBwd) {
                        hash_t canonicalHash = std::min(hashFwd, hashBwd);
                        
                        // Track first position where we saw this hash
                        if (hashFirstPos.find(canonicalHash) == hashFirstPos.end()) {
                            hashFirstPos[canonicalHash] = i;
                        }
                        
                        // Add to MinHash sketch
                        sketch.add(canonicalHash);
                    }
                }
                
                if (ambig_kmer_count > 0) {
                    ambig_kmer_count--;
                }
            }
            if (progress && len >= kmerSize) progress->increment((len - kmerSize + 1) & 0xFFFFF);

            // Convert MinHash sketch to MinmerInfo objects
            // Each hash in the sketch gets ONE entry at its first position
            auto finalSketch = sketch.getSketch();
            for (hash_t hash : finalSketch) {
                if (hashFirstPos.find(hash) != hashFirstPos.end()) {
                    offset_t pos = hashFirstPos[hash];
                    minmerIndex.push_back(MinmerInfo{
                        hash,
                        pos,                    // wpos
                        pos + windowSize,       // wpos_end (using windowSize as the span)
                        seqCounter,
                        strnd::FWD             // Simplified: not tracking strand
                    });
                }
            }
            
            // Sort by position
            std::sort(minmerIndex.begin(), minmerIndex.end(),
                [](const T& a, const T& b) { return a.wpos < b.wpos; });
        }

        /**
         * @brief       Compute winnowed minmers from a given sequence and add to the index
         * @param[out]  minmerIndex  table storing minmers and their position as we compute them
         * @param[in]   seq             pointer to input sequence
         * @param[in]   len             length of input sequence
         * @param[in]   kmerSize
         * @param[in]   windowSize
         * @param[in]   sketchSize      sketch size.
         * @param[in]   seqCounter      current sequence number, used while saving the position of minimizer
         */
        template <typename T>
          inline void addMinmers(std::vector<T> &minmerIndex,
              char* seq, offset_t len,
              int kmerSize,
              int windowSize,
              int alphabetSize,
              int sketchSize,
              seqno_t seqCounter,
              progress_meter::ProgressMeter* progress)
          {
            /**
             * Double-ended queue (saves minimum at front end)
             * Saves pair of the minimizer and the position of hashed kmer in the sequence
             * Position of kmer is required to discard kmers that fall out of current window
             */
            std::deque< std::tuple<hash_t, strand_t, offset_t> > Q;
            using MinmerKmerPair_t = std::pair<MinmerInfo, std::deque<KmerInfo>>;

            // Sort by hash, then by position
            constexpr auto KIHeap_cmp = [](KmerInfo& a, KmerInfo& b)
              {return std::tie(a.hash, a.pos) > std::tie(b.hash, b.pos);};
            using windowMap_t = std::map<hash_t, MinmerKmerPair_t>;
            windowMap_t sortedWindow;
            std::vector<KmerInfo> heapWindow;

            makeUpperCaseAndValidDNA(seq, len);

            //Reverse-complement the whole sequence once
            std::unique_ptr<char[]> seqRev(new char[len]);
            if(alphabetSize == 4) //not protein
              CommonFunc::reverseComplement(seq, seqRev.get(), len);

            // Get distance until last "N"
            int ambig_kmer_count = 0;

            // usleep(5*1000); // milisecond test

            for(offset_t i = 0; i < len - kmerSize + 1; i++)
            {
                // Batch updates: one shared atomic per 2^20 k-mers
                if (progress && (i & 0xFFFFF) == 0xFFFFF) progress->increment(0x100000);
              //The serial number of current sliding window
              //First valid window appears when i = windowSize - 1
              offset_t currentWindowId = i + kmerSize - windowSize;

              // Remove expired kmers from heap
              if (heapWindow.size() > 2*windowSize)
              {
                heapWindow.erase(
                    std::remove_if(
                      heapWindow.begin(),
                      heapWindow.end(),
                      [currentWindowId](KmerInfo& ki) { return ki.pos < currentWindowId; }
                    ),
                    heapWindow.end());
                std::make_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
              }

              //Hash kmers
              hash_t hashFwd = CommonFunc::getHash(seq + i, kmerSize);
              hash_t hashBwd;

              if(alphabetSize == 4)
                hashBwd = CommonFunc::getHash(seqRev.get() + (len - i - kmerSize), kmerSize);
              else  //proteins
                hashBwd = std::numeric_limits<hash_t>::max();   //Pick a dummy high value so that it is ignored later

              //Take minimum value of kmer and its reverse complement
              hash_t currentKmer = std::min(hashFwd, hashBwd);


              //Check the strand of this minimizer hash value
              auto currentStrand = hashFwd < hashBwd ? strnd::FWD : strnd::REV;

              //If front minimum is not in the current window, remove it
              if (!Q.empty() && std::get<2>(Q.front()) <  currentWindowId)
              {
                const auto [leaving_hash, leaving_strand, _] = Q.front();

                if (sortedWindow.size() > 0 && leaving_hash <= std::prev(sortedWindow.end())->first)
                {

                  auto& leaving_pair = sortedWindow.find(leaving_hash)->second;

                  // Check if this is the only occurence of this hash in the window
                  if (leaving_pair.second.size() == 1)
                  {
                    leaving_pair.first.wpos_end = currentWindowId;
                    minmerIndex.push_back(leaving_pair.first);
                    sortedWindow.erase(leaving_hash);
                  }
                  else
                  {
                    // Not removing hash, but need to adjust the strand
                    if (leaving_pair.first.strand - leaving_strand == 0
                            || leaving_pair.first.strand == 0)
                    {
                      leaving_pair.first.wpos_end = currentWindowId;
                      minmerIndex.push_back(leaving_pair.first);
                      leaving_pair.first.wpos = currentWindowId;
                      leaving_pair.first.wpos_end = -1;
                    }
                    leaving_pair.first.strand -= leaving_strand;

                    // Remove position from poslist
                    leaving_pair.second.pop_front();
                  }
                }
                Q.pop_front();
              }

              if (seq[i+kmerSize-1] == 'N')
              {
                ambig_kmer_count = kmerSize;
              }
              //Consider non-symmetric kmers only
              if(hashBwd != hashFwd && ambig_kmer_count == 0)
              {
                // Add current hash to window
                Q.push_back(std::make_tuple(currentKmer, currentStrand, i));

                // Membership implies currentKmer <= max key
                auto kmer_it = (!sortedWindow.empty() && currentKmer <= sortedWindow.rbegin()->first)
                    ? sortedWindow.find(currentKmer) : sortedWindow.end();
                if (kmer_it != sortedWindow.end())
                {
                  auto& current_pair = kmer_it->second;
                  current_pair.second.emplace_back(KmerInfo {currentKmer, seqCounter, i, currentStrand});
                  // Not removing hash, but need to adjust the strand
                  if (current_pair.first.strand + currentStrand == 0
                          || current_pair.first.strand == 0)
                  {
                    current_pair.first.wpos_end = currentWindowId;
                    minmerIndex.push_back(current_pair.first);
                    current_pair.first.wpos = currentWindowId;
                    current_pair.first.wpos_end = -1;
                  }
                  current_pair.first.strand += currentStrand;
                }
                // Going in the heap
                else
                {
                  heapWindow.emplace_back(KmerInfo {currentKmer, seqCounter, i, currentStrand});
                  std::push_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
                }
              }
              if (ambig_kmer_count > 0)
              {
                ambig_kmer_count--;
              }

              // Add kmers from heap to window until full
              if(currentWindowId >= 0)
              {
                // Ignore expired kmers
                while (!heapWindow.empty() && heapWindow.front().pos < currentWindowId)
                {
                  std::pop_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
                  heapWindow.pop_back();
                }

                //TODO leq?
                if (sortedWindow.size() > 0 && heapWindow.size() > 0
                    && sortedWindow.size() == sketchSize
                    && (heapWindow.front().hash < std::prev(sortedWindow.end())->first))
                {
                  auto& largest = std::prev(sortedWindow.end())->second;
                  // Add largest to index
                  largest.first.wpos_end = currentWindowId;
                  minmerIndex.push_back(largest.first);

                  // Add kmers back to heap
                  for (KmerInfo& kmer : largest.second)
                  {
                    if (kmer.pos > currentWindowId) {
                        heapWindow.push_back(kmer);
                        std::push_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
                    }
                  }

                  // Remove from window
                  sortedWindow.erase(largest.first.hash);
                }

                while (!heapWindow.empty() && sortedWindow.size() < sketchSize)
                {
                  if (heapWindow.front().pos < currentWindowId)
                  {
                    std::pop_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
                    heapWindow.pop_back();
                  }
                  // Add kmers of same value
                  const KmerInfo newKmer = heapWindow.front();
                  sortedWindow[newKmer.hash].first = MinmerInfo{newKmer.hash, currentWindowId, -1, seqCounter, 0};
                  while (!heapWindow.empty() && heapWindow.front().hash == newKmer.hash)
                  {
                    sortedWindow[newKmer.hash].second.push_back(heapWindow.front());
                    sortedWindow[newKmer.hash].first.strand += heapWindow.front().strand;
                    std::pop_heap(heapWindow.begin(), heapWindow.end(), KIHeap_cmp);
                    heapWindow.pop_back();
                  }
                }
              }
            }
            if (progress && len >= kmerSize) progress->increment((len - kmerSize + 1) & 0xFFFFF);

            // Add remaining open minmer windows
            uint64_t rank = 1;
            auto iter = sortedWindow.begin();
            while (iter != sortedWindow.end() && rank <= sketchSize)
            {
              if (iter->second.first.wpos != -1)
              {
                iter->second.first.wpos_end = len - kmerSize + 1;
                minmerIndex.push_back(iter->second.first);
              }
              std::advance(iter, 1);
              rank += 1;
            }

            //// TODO Not sure why these are occuring but they are a bug
            minmerIndex.erase(
                std::remove_if(
                  minmerIndex.begin(),
                  minmerIndex.end(),
                  [](auto& mi) { return mi.wpos < 0 || mi.wpos_end < 0 || mi.wpos == mi.wpos_end; }),
                minmerIndex.end());


            //// Split up windows longer than windowSize into chunks of windowSize or less
            std::vector<MinmerInfo> chunkedMIs;
            std::for_each(minmerIndex.begin(), minmerIndex.end(), [&chunkedMIs, windowSize, kmerSize] (auto& mi) {
              mi.strand = mi.strand < 0 ? (mi.strand == 0 ? strnd::AMBIG : strnd::REV) : strnd::FWD;
              if (mi.wpos_end > mi.wpos + windowSize) {
                for (int chunk = 0; chunk < std::ceil(float(mi.wpos_end - mi.wpos) / float(windowSize)); chunk++) {
                  chunkedMIs.push_back(
                    MinmerInfo{
                      mi.hash,
                      mi.wpos + chunk*windowSize,
                      std::min(mi.wpos + chunk*windowSize + windowSize, mi.wpos_end),
                      mi.seqId,
                      mi.strand
                    }
                  );
                }
              }
            });
            minmerIndex.erase(
                std::remove_if(
                  minmerIndex.begin(),
                  minmerIndex.end(),
                  [windowSize](auto& mi) { return mi.wpos_end - mi.wpos > windowSize; }),
                minmerIndex.end());
            minmerIndex.insert(minmerIndex.end(), chunkedMIs.begin(), chunkedMIs.end());

            // Sort the index based on start position
            std::sort(minmerIndex.begin(), minmerIndex.end(), [](auto& l, auto& r) {return std::tie(l.wpos, l.wpos_end) < std::tie(r.wpos, r.wpos_end);});

            //// No duplicate windows
            //// TODO These should not be occurring. They happen rarely, so just deleting them for now
            //// but need to fix eventually
            minmerIndex.erase(
                std::unique(
                  minmerIndex.begin(),
                  minmerIndex.end(),
                  [](auto& l, auto& r) { return (l.wpos == r.wpos) && (l.hash == r.hash); }),
                minmerIndex.end());

          }

        /**
          * @brief           Functor for comparing tuples by single index layer
          * @tparam layer    Tuple's index which is used for comparison
          * @tparam op       comparator, default as std::less
          */
        template<size_t layer, template<typename> class op = std::less>
        struct TpleComp {
            //Compare two tuples using their values
            template<typename T>
            bool operator()(T const &t1, T const &t2) {
                return op<typename std::tuple_element<layer, T>::type>()(std::get<layer>(t1), std::get<layer>(t2));
            }
        };

        /**
         * @brief                   computes the total size of reference in bytes
         * @param[in] refSequences  vector of reference files
         * @return                  total size
         */
        inline uint64_t getReferenceSize(const std::vector<std::string> &refSequences) {
            uint64_t count = 0;

            for (auto &f : refSequences) {
                //Open the file as binary, and set the position to end
                std::ifstream in(f, std::ifstream::ate | std::ifstream::binary);

                //the position of the current character
                count += (uint64_t) (in.tellg());
            }

            return count;
        }

        // Splitting
        template<typename Out>
        void split(const std::string &s, char delim, Out result) {
            std::stringstream ss(s);
            std::string item;
            while (std::getline(ss, item, delim)) {
                *(result++) = item;
            }
        }

        std::vector<std::string> split(const std::string &s, char delim) {
            std::vector<std::string> elems;
            split(s, delim, std::back_inserter(elems));
            return elems;
        }

        uint64_t estimateUniqueKmers(uint64_t sequenceLength, int kmerSize) {
            // Calculate the theoretical maximum number of k-mers
            uint64_t maxKmers = sequenceLength - kmerSize + 1;

            // Calculate the probability of a k-mer being unique
            // This uses the "Birthday Problem" approach
            double probabilityUnique = std::exp(-static_cast<double>(maxKmers) / std::pow(4, kmerSize));

            // Estimate the number of unique k-mers
            uint64_t estimatedUnique = maxKmers * (1 - probabilityUnique);

            return estimatedUnique;
        }
    }
}

#endif
