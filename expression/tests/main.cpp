int test_tensor();
int test_condensation();
int main() {
    if(int result=test_tensor())return result;
    return test_condensation();
}
