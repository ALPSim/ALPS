/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                                 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations                  *
 *                                                                                 *
 * ALPS Libraries                                                                  *
 *                                                                                 *
 * Copyright (C) 2010        by Andreas Hehn <hehn@phys.ethz.ch>                   *
 *                                                                                 *
 * ALPS Project: https://alps.comp-phys.org/                                       *
 * SPDX-License-Identifier: MIT                                                    *
 *                                                                                 *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "matrix_unit_tests.hpp"
#include <new>

using alps::numeric::matrix;

// Force allocation failures without asking the operating system for enormous
// allocations (sanitizer allocators may abort instead of throwing).
template<class T>
struct failing_matrix_storage : std::vector<T> {
    failing_matrix_storage() = default;
    failing_matrix_storage(std::size_t size, T const& value)
        : std::vector<T>(size, value) {}
    explicit failing_matrix_storage(std::size_t) { throw std::bad_alloc(); }
};

template<class T> class Matrix : public ::testing::Test {};
TYPED_TEST_SUITE(Matrix, test_types);

template<class T> class MixedMatrix : public ::testing::Test {};
TYPED_TEST_SUITE(MixedMatrix, test_type_pairs);

TYPED_TEST(Matrix, constructors_test)
{
    using T = TypeParam;
    matrix<T> a;
    EXPECT_EQ(num_rows(a), 0u );
    EXPECT_EQ(num_cols(a), 0u );

    matrix<T> b(10,10);
    EXPECT_EQ(num_rows(b), 10u );
    EXPECT_EQ(num_cols(b), 10u );
    for(unsigned int i=0; i<10; ++i)
        for(unsigned int j=0; j<10; ++j)
            EXPECT_EQ(b(i,j), T());

    matrix<T> c(15,5,5);
    EXPECT_EQ(num_rows(c), 15u );
    EXPECT_EQ(num_cols(c), 5u );
    for(unsigned int i=0; i<15; ++i)
        for(unsigned int j=0; j<5; ++j)
            EXPECT_EQ(c(i,j), T(5));
}

TYPED_TEST(Matrix, column_constructors_test)
{
    using T = TypeParam;
    std::size_t num_of_cols = 20;
    std::size_t num_of_rows = 30;
    std::vector<std::vector<T> > original(num_of_cols,std::vector<T>(num_of_rows) );
    T iota = 1;
    for(std::size_t i=0; i < original.size(); ++i)
        iota = fill_range_with_numbers(original[i].begin(),original[i].end(),iota);

    typedef typename std::vector<T>::iterator iterator;
    std::vector<std::pair<iterator,iterator> > columns;
    for(std::size_t i=0; i < original.size(); ++i)
        columns.push_back(std::make_pair(original[i].begin(),original[i].end()));

    matrix<T> a(columns);

    for(std::size_t j=0; j < num_of_cols; ++j)
        for(std::size_t i=0; i < num_of_rows; ++i)
            EXPECT_EQ(a(i,j),original[j][i]);
}

TYPED_TEST(Matrix, copy_swap_test)
{
    using T = TypeParam;
    matrix<T> a(10,10,1);
    matrix<T> b(1,1,0);
    matrix<T> c(a);
    matrix<T> d(b);
    swap(a,b);
    EXPECT_EQ(a,d);
    EXPECT_EQ(b,c);
}

TYPED_TEST(Matrix, assignement_test)
{
    using T = TypeParam;
    matrix<T> a(10,10,1);
    matrix<T> b(1,1,0);
    b = a;
    EXPECT_EQ(a,b);
    b(0,0) = 5;
    EXPECT_EQ(a(0,0) != b(0,0), true);
}

TYPED_TEST(Matrix, row_iterator_test)
{
    using T = TypeParam;
    matrix<T> a(10,20);
    fill_matrix_with_numbers(a);

    for(unsigned int i=0; i<num_rows(a); ++i)
    {
        std::pair<typename matrix<T>::row_element_iterator, typename matrix<T>::row_element_iterator> range(row(a,i));
        unsigned int j=0;
        for(typename matrix<T>::const_row_element_iterator it(range.first); it != range.second; ++it)
        {
            EXPECT_EQ(a(i,j), *it);
            ++j;
        }
    }
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ(a(i,j),T(i+j));
}

TYPED_TEST(Matrix, col_iterator_test)
{
    using T = TypeParam;
    matrix<T> a(10,20);
    fill_matrix_with_numbers(a);
    for(unsigned int j=0; j<num_cols(a); ++j)
    {
        std::pair<typename matrix<T>::col_element_iterator, typename matrix<T>::col_element_iterator> range(col(a,j));
        unsigned int i=0;
        for(typename matrix<T>::const_col_element_iterator it(range.first); it != range.second; ++it)
        {
            EXPECT_EQ(a(i,j), *it);
            ++i;
        }
    }
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ(a(i,j),T(i+j));
}

TYPED_TEST(Matrix, diagonal_iterator_test)
{
    using T = TypeParam;
    typedef typename matrix<T>::diagonal_iterator       diagonal_iterator;
    typedef typename matrix<T>::const_diagonal_iterator const_diagonal_iterator;
    using std::distance;

    unsigned int const dim[] = {10,20};
    for(int i = 0; i < 2; ++i)
    {
        matrix<T> a(dim[i],dim[1-i]);
        fill_matrix_with_numbers(a);
        matrix<T> const b(a);

        unsigned int k = 0;
        std::pair<diagonal_iterator,diagonal_iterator> r_a = diagonal(a);
        std::pair<const_diagonal_iterator,const_diagonal_iterator> r_b = diagonal(b);
        EXPECT_EQ(distance(r_a.first,r_a.second), static_cast<std::ptrdiff_t>((std::min)(num_rows(a),num_cols(a))));
        EXPECT_EQ(distance(r_b.first,r_b.second), static_cast<std::ptrdiff_t>((std::min)(num_rows(a),num_cols(a))));
        while(r_a.first != r_a.second) {
            EXPECT_EQ(a(k,k), *r_a.first);
            EXPECT_EQ(a(k,k), *r_b.first);
            ++r_a.first;
            ++r_b.first;
            ++k;
        }
    }
}

TYPED_TEST(Matrix, element_iterator_test)
{
    using T = TypeParam;
    matrix<T> a(10,20);
    matrix<T> b(10,20);
    std::pair<typename matrix<T>::element_iterator,typename matrix<T>::element_iterator> range(elements(a));
    fill_range_with_numbers(range.first,range.second,0);

    T k = T(0);
    T sum = T(0);
    for(unsigned int j=0; j<num_cols(a); ++j)
        for(unsigned int i=0; i<num_rows(a); ++i)
        {
            b(i,j) = k;
            sum += k;
            k += T(1);
        }

    T acc = std::accumulate(range.first, range.second,T(0));
    EXPECT_EQ(acc,sum);
    EXPECT_EQ(a,b);
}

TYPED_TEST(Matrix, resize_test)
{
    using T = TypeParam;
    matrix<T> a;

    // Check primitive enlargement
    resize(a,10,5);
    EXPECT_EQ(num_rows(a),10u);
    EXPECT_EQ(num_cols(a),5u);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    // Resize case 1:
    // Enlargement out of the reserved range
    // size1 > reserved_size1_
    unsigned int size1 = a.capacity().first + 10;
    // Check whether enlargement keeps the values of the original matrix
    resize(a,size1,15,1);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( i >=10 || j >= 5)
                EXPECT_EQ(a(i,j),T(1));
            else
                EXPECT_EQ(a(i,j),T(i+j));
        }

    // Resize case 2:
    // Shrinking
    // size1 < reserved_size1
    // size1 < size1_ (-> shrinking)
    resize(a,10,5);
    EXPECT_EQ(a,b);

    // Resize case 3:
    // Enlargement within the already reserved range
    // size1 < reserved_size1
    // size1 > size1_
    resize(a,15,10);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( i >= 10 || j >= 5) EXPECT_EQ(a(i,j),T(0));
            else EXPECT_EQ(a(i,j), T(i+j));
        }
}

TYPED_TEST(Matrix, resize_exception_test)
{
    using T = TypeParam;
    using test_matrix = matrix<T, failing_matrix_storage<T>>;
    test_matrix a(22,18);
    fill_matrix_with_numbers(a);

    // What happens if an exception is thrown?
    // Remains the matrix unchanged if an exception is thrown during the resize process?
    // Case 1: size1 > reserved_size1_
    test_matrix ref(a);
    test_matrix c(a);
    test_matrix d(a);
    EXPECT_THROW(resize(a,32,18), std::bad_alloc);
    EXPECT_EQ(a,ref);

    // Resize case 2:
    // Shrinking in one dimension
    // size1 < reserved_size1
    // size1 < size1_ (-> shrinking)
    EXPECT_THROW(resize(c,1,28), std::bad_alloc);
    EXPECT_EQ(c,ref);

    // Resize case 3:
    // Enlargement within the already reserved range
    // size1 < reserved_size1
    // size1 > size1_
    resize(d,2,5);
    test_matrix ref_d(d);
    EXPECT_THROW(resize(d,4,28), std::bad_alloc);
    EXPECT_EQ(d,ref_d);
}

TYPED_TEST(Matrix, reserve_test)
{
    using T = TypeParam;
    matrix<T> a(22,18);
    fill_matrix_with_numbers(a);

    matrix<T> ref(a);

    // Case 1:
    // size1 > reserved_size1_
    a.reserve(30,30);
    EXPECT_EQ(a,ref);
    EXPECT_EQ(a.capacity().first >= 30 && a.capacity().second >= 30, true);

    // Case 2:
    // size1 < reserved_size1_
    // reserved_size1_*size2 > values_.capacity

    a.reserve(20,40);
    EXPECT_EQ(a,ref);
    EXPECT_EQ(a.capacity().first >= 30 && a.capacity().second >= 40, true);


    // Case 3:
    // size1 < reserved_size1_
    // size2 < size2_
    a.reserve(10,10);
    EXPECT_EQ(a,ref);
    EXPECT_EQ(a.capacity().first >= 30 && a.capacity().second >= 40, true);
}

TYPED_TEST(Matrix, append_rows_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    std::vector<T> data_single(initsize,1);
    std::vector<T> data_multiple(3*initsize,2);
    T iota(0);
    iota = fill_range_with_numbers(data_single.begin(),data_single.end(),iota);
    iota = fill_range_with_numbers(data_multiple.begin(),data_multiple.end(),iota);

    // Append a single row
    append_rows(a, std::make_pair(data_single.begin(), data_single.end()) );
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( i != initsize)
                EXPECT_EQ(a(i,j),b(i,j));
            else
                EXPECT_EQ(a(i,j),T(j));
        }
    // Append multiple rows
    append_rows(a, std::make_pair(data_multiple.begin(),data_multiple.end()),3);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( i < initsize)
                EXPECT_EQ(a(i,j),b(i,j));
            else
            {
                switch (i)
                {
                    case initsize:
                        EXPECT_EQ(a(i,j),T(j));
                        break;
                    case initsize+1:
                        EXPECT_EQ(a(i,j),T(j+initsize));
                        break;
                    case initsize+2:
                        EXPECT_EQ(a(i,j),T(j+2*initsize));
                        break;
                    case initsize+3:
                        EXPECT_EQ(a(i,j),T(j+3*initsize));
                        break;
                    default:
                        // There should not be any other row
                        // Report an error
                        EXPECT_TRUE( true == false);
                }
            }

        }
}

TYPED_TEST(Matrix, append_cols_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    std::vector<T> data_single(initsize,1);
    std::vector<T> data_multiple(3*initsize,2);
    T iota(0);
    iota = fill_range_with_numbers(data_single.begin(),data_single.end(),iota);
    iota = fill_range_with_numbers(data_multiple.begin(),data_multiple.end(),iota);

    // Append a single column
    append_cols(a, std::make_pair(data_single.begin(), data_single.end()) );
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( j != initsize)
                EXPECT_EQ(a(i,j),b(i,j));
            else
                EXPECT_EQ(a(i,j),T(i));
        }
    // Append multiple rows
    append_cols(a, std::make_pair(data_multiple.begin(),data_multiple.end()),3);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if( j < initsize)
                EXPECT_EQ(a(i,j),b(i,j));
            else
            {
                switch (j)
                {
                    case initsize:
                        EXPECT_EQ(a(i,j),T(i));
                        break;
                    case initsize+1:
                        EXPECT_EQ(a(i,j),T(i+initsize));
                        break;
                    case initsize+2:
                        EXPECT_EQ(a(i,j),T(i+2*initsize));
                        break;
                    case initsize+3:
                        EXPECT_EQ(a(i,j),T(i+3*initsize));
                        break;
                    default:
                        // There should not be any other column
                        // Report an error
                        EXPECT_TRUE( true == false);
                }
            }
        }
}

TYPED_TEST(Matrix, remove_rows_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    // remove the last row
    remove_rows(a,initsize-1);
    // remove the first row
    remove_rows(a,0);
    //remove some rows in the middle
    remove_rows(a,5);
    remove_rows(a,11,4);

    EXPECT_EQ(num_rows(a),initsize-7);

    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if(i<5)
                EXPECT_EQ(a(i,j),b(i+1,j));
            else if (i < 11)
                EXPECT_EQ(a(i,j),b(i+2,j));
            else
                EXPECT_EQ(a(i,j),b(i+6,j));
        }

    matrix<T> c(b);

}

TYPED_TEST(Matrix, remove_cols_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    // remove the last row
    remove_cols(a,initsize-1);
    // remove the first row
    remove_cols(a,0);
    //remove some cols in the middle
    remove_cols(a,5);
    remove_cols(a,11,4);

    EXPECT_EQ(num_cols(a),initsize-7);

    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            if(j<5)
                EXPECT_EQ(a(i,j),b(i,j+1));
            else if (j < 11)
                EXPECT_EQ(a(i,j),b(i,j+2));
            else
                EXPECT_EQ(a(i,j),b(i,j+6));
        }

    matrix<T> c(b);

}

TYPED_TEST(Matrix, insert_rows_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    std::vector<T> data_single(20,1);
    std::vector<T> data_multiple(3*initsize,2);
    T iota(0);
    iota = fill_range_with_numbers(data_single.begin(),data_single.end(),iota);
    iota = fill_range_with_numbers(data_multiple.begin(),data_multiple.end(),iota);

    // Insert a row in for the 0th line, the last line and in the middle
    insert_rows(a, initsize, std::make_pair(data_single.begin(), data_single.end()) );
    insert_rows(a, 0, std::make_pair(data_single.begin(), data_single.end()) );
    insert_rows(a, 5, std::make_pair(data_single.begin(), data_single.end()) );
    insert_rows(a, 8, std::make_pair(data_multiple.begin(),data_multiple.end()),3);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            switch(i)
            {
                case 0:
                case 5:
                case 25:
                    EXPECT_EQ(a(i,j),T(j));
                    break;
                case 8:
                case 9:
                case 10:
                    EXPECT_EQ(a(i,j),T(j+(i-7)*initsize));
                    break;
                default:
                    if( i>10 )
                        EXPECT_EQ(a(i,j),b(i-5,j));
                    else if( i>5 )
                        EXPECT_EQ(a(i,j),b(i-2,j));
                    else
                        EXPECT_EQ(a(i,j),b(i-1,j));
            }
        }
}

TYPED_TEST(Matrix, insert_cols_test)
{
    using T = TypeParam;
    const unsigned int initsize = 20;
    matrix<T> a(initsize,initsize);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    std::vector<T> data_single(20,1);
    std::vector<T> data_multiple(3*initsize,2);
    T iota(0);
    iota = fill_range_with_numbers(data_single.begin(),data_single.end(),iota);
    iota = fill_range_with_numbers(data_multiple.begin(),data_multiple.end(),iota);

    // Insert a column in for the 0th line, the last line and in the middle
    insert_cols(a, initsize, std::make_pair(data_single.begin(), data_single.end()) );
    insert_cols(a, 0, std::make_pair(data_single.begin(), data_single.end()) );
    insert_cols(a, 5, std::make_pair(data_single.begin(), data_single.end()) );
    insert_cols(a, 8, std::make_pair(data_multiple.begin(),data_multiple.end()),3);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
        {
            switch(j)
            {
                case 0:
                case 5:
                case 25:
                    EXPECT_EQ(a(i,j),T(i));
                    break;
                case 8:
                case 9:
                case 10:
                    EXPECT_EQ(a(i,j),T(i+(j-7)*initsize));
                    break;
                default:
                    if( j>10 )
                        EXPECT_EQ(a(i,j),b(i,j-5));
                    else if( j>5 )
                        EXPECT_EQ(a(i,j),b(i,j-2));
                    else
                        EXPECT_EQ(a(i,j),b(i,j-1));
            }
        }
}

TYPED_TEST(Matrix, plus_assign_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    a += b;
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ( a(i,j), T((i+j)*2) );

    a += a;
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ( a(i,j), T((i+j)*4) );
}

TYPED_TEST(Matrix, minus_assign_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    matrix<T> zero(20,30,T(0));
    fill_matrix_with_numbers(a);
    matrix<T> b(a);
    a += b;
    a -= b;
    EXPECT_EQ(a,b);

    a -= a;
    EXPECT_EQ(a,zero);
}

TYPED_TEST(Matrix, multiplies_assign_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    matrix<T> zero(20,30,T(0));
    fill_matrix_with_numbers(a);
    matrix<T> b(a);
    a *= T(1);
    EXPECT_EQ(a,b);
    a *= T(0);
    EXPECT_EQ(a,zero);

    fill_matrix_with_numbers(a);
    a *= T(2);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ( a(i,j), T(i+j)*T(2) );
}

TYPED_TEST(Matrix, plus_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);

    matrix<T> c = a + b;
    a +=b;
    EXPECT_EQ(c,a);
}

TYPED_TEST(Matrix, minus_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);
    a += b;
    matrix<T> c = a - b;
    EXPECT_EQ(c,b);
}

TYPED_TEST(Matrix, multiplies_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    fill_matrix_with_numbers(a);
    matrix<T> b(a);
    matrix<T> ref_b(b);
    a*= T(2);
    matrix<T> c = T(2) * b;
    //TODO Do we really want to assume commutative types?
    matrix<T> d = b * T(2);
    EXPECT_EQ(c,a);
    EXPECT_EQ(d,a);
    EXPECT_EQ(b,ref_b);

    // Check whether or not it works with mixed types.
    // (value_type != T2 ) - at least for non integer types...
    matrix<T> e(b);
    b*= 5;
    for(unsigned int i=0; i<num_rows(c); ++i)
        for(unsigned int j=0; j<num_cols(c); ++j)
        {
            typename matrix<T>::value_type tmp (e(i,j));
            tmp *= 5;
            EXPECT_EQ(b(i,j),tmp);
        }
    matrix<T> ref_e(e);
    matrix<T> f ( e * 5 );
    matrix<T> g ( 5 * e );
    EXPECT_EQ(b,f);
    EXPECT_EQ(b,g);
    EXPECT_EQ(ref_e,e);

}

TYPED_TEST(Matrix, matrix_vector_multiply_test)
{
    using T = TypeParam;
    alps::numeric::matrix<T> a(20,30);
    alps::numeric::vector<T> v(30);
    fill_matrix_with_numbers(a);
    fill_range_with_numbers(v.begin(),v.end(),T(0));
    alps::numeric::matrix<T> a_(a);
    alps::numeric::vector<T> v_(v);

    alps::numeric::vector<T> result(a*v);
    EXPECT_EQ(result.size(),num_rows(a));
    EXPECT_EQ(a,a_);
    EXPECT_EQ(v,v_);
    for(unsigned int i=0; i<num_rows(a); ++i)
    {
        T row_result(0);
        for(unsigned int j=0; j<num_cols(a); ++j)
            row_result += a(i,j)*v(j);
        EXPECT_EQ(result(i),row_result);
    }
}

TYPED_TEST(Matrix, gemv_test)
{
    using T = TypeParam;
    alps::numeric::matrix<T> a(20,30);
    alps::numeric::vector<T> v(30);
    alps::numeric::vector<T> r(20);
    fill_matrix_with_numbers(a);
    fill_range_with_numbers(v.begin(),v.end(),T(0));
    fill_range_with_numbers(r.begin(),r.end(),T(0));
    alps::numeric::matrix<T> a_(a);
    alps::numeric::vector<T> v_(v);

    gemv(a,v,r);

    EXPECT_EQ(r.size(),num_rows(a));
    EXPECT_EQ(a,a_);
    EXPECT_EQ(v,v_);
    for(unsigned int i=0; i<num_rows(a); ++i)
    {
        T row_result(0);
        for(unsigned int j=0; j<num_cols(a); ++j)
            row_result += a(i,j)*v(j);
        EXPECT_EQ(r(i),row_result);
    }
}

TYPED_TEST(MixedMatrix, matrix_vector_multiply_mixed_types_test)
{
    using TPair = TypeParam;
    // -alps::numeric::matrix<T> * std::vector<int>
    typedef typename TPair::first_type     first_type;
    typedef typename TPair::second_type    second_type;
    typedef typename TPair::result_type    result_type;

    alps::numeric::matrix<first_type> a(20,30);
    alps::numeric::vector<second_type> v(30);
    fill_matrix_with_numbers(a);
    fill_range_with_numbers(v.begin(),v.end(),0);
    alps::numeric::matrix<first_type> a_(a);
    alps::numeric::vector<second_type> v_(v);

    alps::numeric::vector<result_type> result = a*v;
    EXPECT_EQ(result.size(),num_rows(a));
    EXPECT_EQ(a,a_);
    EXPECT_EQ(v,v_);
    for(unsigned int i=0; i<num_rows(a); ++i)
    {
        result_type row_result(0);
        for(unsigned int j=0; j<num_cols(a); ++j)
            row_result += a(i,j)*v(j);
        EXPECT_EQ(result(i),row_result);
    }
}

TYPED_TEST(Matrix, matrix_matrix_multiply_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    matrix<T> b(30,50);
    fill_matrix_with_numbers(a);
    fill_matrix_with_numbers(b);

    matrix<T> c = a * b;

    EXPECT_EQ(num_rows(c), num_rows(a));
    EXPECT_EQ(num_cols(c), num_cols(b));

    for(unsigned int i=0; i<num_rows(c); ++i)
        for(unsigned int j=0; j<num_cols(c); ++j)
        {
            T result(0);
            for(unsigned int k=0; k< num_cols(a); ++k)
                result += a(i,k) * b(k,j);
            EXPECT_EQ(c(i,j),result);
        }
}

TYPED_TEST(Matrix, gemm_test)
{
    using T = TypeParam;
    matrix<T> a(20,30);
    matrix<T> b(30,50);
    matrix<T> c(20,50);
    fill_matrix_with_numbers(a);
    fill_matrix_with_numbers(b);
    fill_matrix_with_numbers(c);

    gemm(a,b,c);

    EXPECT_EQ(num_rows(c), num_rows(a));
    EXPECT_EQ(num_cols(c), num_cols(b));

    for(unsigned int i=0; i<num_rows(c); ++i)
        for(unsigned int j=0; j<num_cols(c); ++j)
        {
            T result(0);
            for(unsigned int k=0; k< num_cols(a); ++k)
                result += a(i,k) * b(k,j);
            EXPECT_EQ(c(i,j),result);
        }
}

// The BLAS and Eigen code paths read the storage through its leading dimension,
// which is larger than the number of rows after a reserve().
namespace {
// Imaginary parts for the complex types, so that a transpose that conjugates
// gives a different result.
template <typename T> void add_imaginary_parts(matrix<T>&) {}
template <typename R> void add_imaginary_parts(matrix<std::complex<R> >& m)
{
    for(unsigned int i=0; i<num_rows(m); ++i)
        for(unsigned int j=0; j<num_cols(m); ++j)
            m(i,j) += std::complex<R>(R(0), R(1) + R(i) - R(2*j));
}
}

TYPED_TEST(Matrix, reserved_storage_test)
{
    using T = TypeParam;
    matrix<T> a(3,4), b(4,2), d(3,4);
    fill_matrix_with_numbers(a);
    fill_matrix_with_numbers(b);
    add_imaginary_parts(a);
    add_imaginary_parts(b);
    fill_matrix_with_numbers(d, T(7));
    const matrix<T> a0(a), b0(b);
    a.reserve(8,9);
    b.reserve(11,5);
    d.reserve(6,6);
    ASSERT_EQ(a, a0);

    matrix<T> c(3,2);
    c.reserve(5,7);
    gemm(a,b,c);
    matrix<T> ct(4,4);
    ct.reserve(9,9);
    gemm(transpose(a),a,ct);
    alps::numeric::vector<T> x(4), y(3);
    for(unsigned int k=0; k<4; ++k)
        x[k] = T(k+1);
    gemv(a,x,y);
    // transposed (not conjugated): a^T y, with a's storage padded by reserve
    alps::numeric::vector<T> z(4);
    gemv(transpose(a),y,z);
    for(unsigned int k=0; k<4; ++k)
    {
        T zk(0);
        for(unsigned int i=0; i<3; ++i)
            zk += a0(i,k) * y[i];
        EXPECT_EQ(z[k], zk);
    }
    for(unsigned int i=0; i<3; ++i)
    {
        T yi(0);
        for(unsigned int k=0; k<4; ++k)
            yi += a0(i,k) * x[k];
        EXPECT_EQ(y[i], yi);
        for(unsigned int j=0; j<2; ++j)
        {
            T result(0);
            for(unsigned int k=0; k<4; ++k)
                result += a0(i,k) * b0(k,j);
            EXPECT_EQ(c(i,j), result);
        }
    }
    for(unsigned int i=0; i<4; ++i)
        for(unsigned int j=0; j<4; ++j)
        {
            T result(0);
            for(unsigned int k=0; k<3; ++k)
                result += a0(k,i) * a0(k,j);
            EXPECT_EQ(ct(i,j), result);
        }

    const matrix<T> d0(d);
    d += a;
    d *= T(2);
    for(unsigned int i=0; i<3; ++i)
        for(unsigned int j=0; j<4; ++j)
            EXPECT_EQ(d(i,j), T(2) * (d0(i,j) + a0(i,j)));
}

TYPED_TEST(Matrix, conjugate_test)
{
    using T = TypeParam;
    using alps::numeric::conj;
    matrix<T> a(10,20);
    fill_matrix_with_numbers(a);

    matrix<T> b(a);
    conj_inplace(a);
    for(unsigned int i=0; i<num_rows(a); ++i)
        for(unsigned int j=0; j<num_cols(a); ++j)
            EXPECT_EQ(a(i,j),conj(b(i,j)));

    matrix<T> c(conj(a));

    EXPECT_EQ(c,b);
}

TYPED_TEST(Matrix, transpose_inplace_squared_test)
{
    using T = TypeParam;
    matrix<T> a(30,30);
    fill_matrix_with_numbers(a);

    matrix<T> b(a);

    transpose_inplace(b);

    for(unsigned int j=0; j < num_cols(a); ++j)
        for(unsigned int i=0; i < num_rows(a); ++i)
            EXPECT_EQ(a(i,j),b(j,i));
}

TYPED_TEST(Matrix, transpose_inplace_test)
{
    using T = TypeParam;
    matrix<T> a(30,10);
    fill_matrix_with_numbers(a);

    matrix<T> b(a);

    transpose_inplace(b);

    for(unsigned int j=0; j < num_cols(a); ++j)
        for(unsigned int i=0; i < num_rows(a); ++i)
            EXPECT_EQ(a(i,j),b(j,i));

    matrix<T> c(10,30);
    fill_matrix_with_numbers(c);
    matrix<T> d(c);

    transpose_inplace(d);
    for(unsigned int j=0; j < num_cols(c); ++j)
        for(unsigned int i=0; i < num_rows(c); ++i)
            EXPECT_EQ(c(i,j),d(j,i));
}
